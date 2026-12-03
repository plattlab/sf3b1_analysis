#!/usr/bin/env python3
"""Hierarchy-aware redundancy removal for GO and Reactome enrichment results.

Enrichment lists are redundant because gene sets are nested: GO and Reactome are hierarchies and a
gene in a specific term also sits in its parents (true-path rule), so one signal is reported under
many related names. This module collapses that redundancy without merging independent processes
that merely share genes.

Rule. Terms are processed from most to least significant. A term is removed ("collapsed into" a
retained term) iff an already-retained, more significant term k exists such that
  (1) the two are hierarchically connected -- one is an ancestor of the other, or they share a
      descendant (e.g. sterol- and alcohol-biosynthesis both contain cholesterol biosynthesis); and
  (2) they report the same evidence -- >= `overlap` (default 0.8) of the smaller term's driving
      genes are shared (ORA: the overlap genes; preranked GSEA: the leading edge).
GO BP and MF are separate ontologies with no links between them. An MF term is folded into a more
significant BP term when >= `overlap` of the MF term's driving genes lie in the BP term: an activity
folded into the process it serves (e.g. amino-acid transporter activity -> amino-acid import). A BP term
is never folded into an MF term, since a generic activity (e.g. "protein dimerization activity") would
otherwise absorb unrelated processes whose genes happen to share it. GSEA terms are only compared within
the same NES direction. Terms that cannot be mapped are never removed.

Ontology versions must match the gene-set release. For MSigDB 2023.2:
  GO       : releases/2023-07-27 go-basic.obo      (maps 100% of the GO set names)
  Reactome : v86 ReactomePathways.txt + ReactomePathwaysRelation.txt  (maps 99.6%)
Stdlib only, so it runs in any python3.

CLI:
  term_redundancy.py go       --in T.tsv --obo go-basic.obo --out K.tsv --collapsed C.tsv [--sig 0.05]
  term_redundancy.py reactome --in T.tsv --pathways P.txt --relations R.txt --out K.tsv --collapsed C.tsv [--sig 0.25]
"""
import argparse
import csv
import math
import re
from collections import defaultdict

OVERLAP = 0.8


def _key(s, plus="PLUS"):
    return re.sub(r"[^A-Za-z0-9]+", "_", str(s).replace("+", plus)).strip("_").upper()


def _f(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return math.inf


def _genes(s):
    return {g for g in str(s).split(";") if g and g != "nan"}


def _prog_key(p):
    try:
        return int(str(p).replace("program_", ""))
    except ValueError:
        return 10 ** 9


class Ontology:
    """A term DAG (parents/children), a namespace per term and an MSigDB-name -> term-ID index."""

    def __init__(self):
        self.children = defaultdict(set)
        self.ns, self.index, self.version = {}, {}, ""
        self._desc = {}

    def descendants(self, t):
        """t and all its descendants."""
        if t not in self._desc:
            out, stack = {t}, [t]
            while stack:
                for c in self.children.get(stack.pop(), ()):
                    if c not in out:
                        out.add(c)
                        stack.append(c)
            self._desc[t] = out
        return self._desc[t]

    def connected(self, a, b):
        """Ancestor/descendant, or sharing at least one descendant."""
        return bool(self.descendants(a) & self.descendants(b))


class GO(Ontology):
    PREFIX = {"biological_process": "GOBP", "molecular_function": "GOMF", "cellular_component": "GOCC"}
    RELS = {"part_of", "regulates", "positively_regulates", "negatively_regulates"}   # go-basic relations

    def __init__(self, obo_path):
        super().__init__()
        cur, syn = None, defaultdict(list)

        def commit(c):
            if c and str(c.get("id", "")).startswith("GO:") and not c.get("obsolete"):
                self.ns[c["id"]] = c.get("ns", "")
                for p in c["parents"]:
                    self.children[p].add(c["id"])
                self.index.setdefault((self.PREFIX.get(c.get("ns"), "GO"), _key(c.get("name", ""))), c["id"])
                syn[c["id"]] = c["syn"]

        with open(obo_path) as f:
            for line in f:
                line = line.rstrip("\n")
                if not self.version and line.startswith("data-version:"):
                    self.version = line.split(":", 1)[1].strip()
                if line == "[Term]" or line.startswith("["):
                    commit(cur)
                    cur = {"parents": [], "syn": []} if line == "[Term]" else None
                    continue
                if cur is None or not line:
                    continue
                k, _, v = line.partition(": ")
                if k in ("id", "name"):
                    cur[k] = v
                elif k == "namespace":
                    cur["ns"] = v
                elif k == "is_a":
                    cur["parents"].append(v.split()[0])
                elif k == "relationship" and v.split()[0] in self.RELS:
                    cur["parents"].append(v.split()[1])
                elif k == "is_obsolete" and v.strip() == "true":
                    cur["obsolete"] = True
                elif k == "synonym":
                    m = re.match(r'"(.*)" EXACT', v)
                    if m:
                        cur["syn"].append(m.group(1))
            commit(cur)
        for tid, names in syn.items():                  # exact synonyms after primary names
            for s in names:
                self.index.setdefault((self.PREFIX.get(self.ns[tid], "GO"), _key(s)), tid)

    def lookup(self, msig_name):
        prefix, _, rest = str(msig_name).partition("_")
        return self.index.get((prefix, _key(rest)))


class Reactome(Ontology):
    def __init__(self, pathways_txt, relations_txt, species="Homo sapiens"):
        super().__init__()
        ids = set()
        with open(pathways_txt) as f:
            for line in f:
                p = line.rstrip("\n").split("\t")
                if len(p) >= 3 and p[2] == species:
                    ids.add(p[0])
                    self.ns[p[0]] = "reactome"
                    for plus in ("PLUS", ""):        # MSigDB drops '+' in Reactome names ("Ca2+" -> CA2)
                        self.index.setdefault("REACTOME_" + _key(p[1], plus), p[0])
        with open(relations_txt) as f:
            for line in f:
                p = line.rstrip("\n").split("\t")
                if len(p) >= 2 and p[0] in ids and p[1] in ids:
                    self.children[p[0]].add(p[1])

    def lookup(self, msig_name):
        return self.index.get(str(msig_name).upper())


def prune(rows, onto, pcol, genes_col, sig_max, overlap=OVERLAP, sign_col=None, tie_col=None,
          raw_col=None, term_col="Term", program_col="program"):
    """Apply the rule per program. Returns (kept, collapsed) lists of dicts.

    kept      : significant, non-redundant rows (+ term_id), sorted by program then significance
    collapsed : removed rows (+ term_id, collapsed_into, gene_overlap)
    tie_col   : optional column whose |value| breaks significance ties (e.g. NES when FDR is floored)
    raw_col   : unadjusted p column breaking the remaining ties — BH adjustment gives many terms the same
                adjusted p, and without it the kept representative would depend on row order. Default:
                'P-value' (Enrichr) or 'NOM p-val' (GSEA) when present. Term name is the final key.
    """
    rows = list(rows)
    if raw_col is None:
        raw_col = next((c for c in ("P-value", "NOM p-val") if rows and c in rows[0]), None)
    by_prog = defaultdict(list)
    for r in rows:
        if _f(r[pcol]) < sig_max:
            by_prog[r[program_col]].append(dict(r))

    def order(r):
        return (_f(r[pcol]), -abs(_f(r[tie_col])) if tie_col else 0.0,
                _f(r[raw_col]) if raw_col else 0.0, str(r[term_col]))

    kept, collapsed = [], []
    for rs in by_prog.values():
        rs.sort(key=order)
        keep = []
        for r in rs:
            tid = onto.lookup(r[term_col])
            r["term_id"] = tid or ""
            G = _genes(r[genes_col])
            sgn = (1 if _f(r[sign_col]) > 0 else -1) if sign_col else 0
            hit, ov = None, 0.0
            if tid and G:
                for k in keep:                           # most significant first
                    if k["_sgn"] != sgn or not k["term_id"] or not k["_G"]:
                        continue
                    shared = len(G & k["_G"])
                    if onto.ns.get(tid) == onto.ns.get(k["term_id"]):   # same DAG: related + smaller term covered
                        ov = shared / min(len(G), len(k["_G"]))
                        if ov >= overlap and onto.connected(tid, k["term_id"]):
                            hit = k
                            break
                    elif (onto.ns.get(tid), onto.ns.get(k["term_id"])) == ("molecular_function",
                                                                          "biological_process"):
                        ov = shared / len(G)                            # activity inside the process it serves
                        if ov >= overlap:
                            hit = k
                            break
            r["_G"], r["_sgn"] = G, sgn
            if hit:
                r["collapsed_into"], r["gene_overlap"] = hit[term_col], f"{ov:.2f}"
                collapsed.append(r)
            else:
                keep.append(r)
        kept.extend(keep)
    for r in kept + collapsed:
        r.pop("_G", None)
        r.pop("_sgn", None)
    kept.sort(key=lambda r: (_prog_key(r[program_col]),) + order(r))
    collapsed.sort(key=lambda r: (_prog_key(r[program_col]),) + order(r))
    return kept, collapsed


def _io(a, onto, pcol, genes_col, sign_col=None, tie_col=None):
    with open(a.inp) as f:
        rd = csv.DictReader(f, delimiter="\t")
        header, rows = rd.fieldnames, list(rd)
    kept, coll = prune(rows, onto, pcol, genes_col, a.sig, a.overlap, sign_col, tie_col)
    for path, data, extra in [(a.out, kept, ["term_id"]),
                              (a.collapsed, coll, ["term_id", "collapsed_into", "gene_overlap"])]:
        with open(path, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=header + extra, delimiter="\t", extrasaction="ignore")
            w.writeheader()
            w.writerows(data)
    unm = sum(1 for r in kept if not r["term_id"])
    print(f"{len(kept) + len(coll)} significant -> {len(kept)} kept, {len(coll)} collapsed "
          f"({unm} unmapped, kept)")


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="kind", required=True)
    for kind, sig in (("go", 0.05), ("reactome", 0.25)):
        s = sub.add_parser(kind)
        s.add_argument("--in", dest="inp", required=True)
        s.add_argument("--out", required=True)
        s.add_argument("--collapsed", required=True)
        s.add_argument("--sig", type=float, default=sig)
        s.add_argument("--overlap", type=float, default=OVERLAP)
        if kind == "go":
            s.add_argument("--obo", required=True)
        else:
            s.add_argument("--pathways", required=True)
            s.add_argument("--relations", required=True)
    a = ap.parse_args()
    if a.kind == "go":
        _io(a, GO(a.obo), "Adjusted P-value", "Genes")
    else:
        _io(a, Reactome(a.pathways, a.relations), "FDR q-val", "Lead_genes", sign_col="NES", tie_col="NES")


if __name__ == "__main__":
    main()
