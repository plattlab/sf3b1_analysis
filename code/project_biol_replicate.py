#!/usr/bin/env python
"""
project_biol_replicate.py — project held-out cells (e.g. a biological replicate)
onto an existing cNMF factorization.

Loads the consensus spectra from a completed cNMF run, applies exactly the
preprocessing cNMF itself factorised (cNMF 1.7.1 `get_norm_counts`: the RAW counts
of the overdispersed genes, each gene divided by its standard deviation (ddof=1)
across the TRAINING cells, no centring; TPM only selects the genes), then
NNLS-projects each held-out cell onto the fixed spectra to obtain a non-negative
usage vector, normalised to sum 1 like cNMF's own usages (for training cells this
reproduces cNMF's own usages). The projected usage rows are concatenated onto the
original usage TSV and written to a new output directory that mirrors the
cNMF run layout. Loadings, best_k, top_genes and spectra_scores are symlinked
so downstream notebooks find every file at the same relative path.

Reuses the Hydra config of run_cnmf.py (conf/cnmf.yaml). Projection-specific keys live
under a `projection:` block that can be passed entirely via CLI overrides.

Example:
  python project_biol_replicate.py \\
    '+projection.days=[d9old]' \\
    '+projection.density_threshold=0.35' \\
    '+projection.output_dir=<output tree>/cnmf_module_analysis_d4d6d9_with_d9old'
  (as run by slurm/submit_d9old_projection.sh)
"""

import sys
from pathlib import Path

import hydra
import numpy as np
import pandas as pd
from omegaconf import DictConfig
from scipy import sparse
from scipy.optimize import nnls

import matplotlib
matplotlib.use("Agg")

from run_cnmf import _pick_count_layer, _dt_str


def _gene_sd(X):
    """Per-gene standard deviation (ddof=1) of a cells x genes count matrix — the divisor cNMF's get_norm_counts
    applies (sc.pp.scale(zero_center=False) on the raw counts of the overdispersed genes)."""
    n = X.shape[0]
    mu = np.asarray(X.mean(axis=0)).ravel()
    sq = X.multiply(X) if sparse.issparse(X) else np.square(X)
    ms = np.asarray(sq.mean(axis=0)).ravel()
    sd = np.sqrt(np.clip((ms - mu ** 2) * n / (n - 1), 0, None))
    sd[sd == 0] = 1.0
    return sd


@hydra.main(version_base=None, config_path="conf", config_name="cnmf")
def main(cfg: DictConfig) -> None:
    if "projection" not in cfg:
        sys.exit(
            "ERROR: missing 'projection' config block. Pass via CLI, e.g.\n"
            "  +projection.days=[d9old] +projection.density_threshold=0.35 "
            "+projection.output_dir=<path>"
        )
    proj = cfg.projection

    output_dir = Path(cfg.paths.output_dir)
    name = cfg.name
    run_dir = output_dir / name

    # --- Resolve K and density threshold ----------------------------------
    if "consensus_k" in proj and proj.consensus_k is not None:
        K = int(proj.consensus_k)
    else:
        best_k_path = run_dir / "best_k.txt"
        if not best_k_path.exists():
            sys.exit(f"ERROR: best_k.txt not found at {best_k_path}; pass "
                     f"+projection.consensus_k=<K> explicitly.")
        K = int(best_k_path.read_text().strip())

    if "density_threshold" not in proj:
        sys.exit("ERROR: pass +projection.density_threshold=<dt> "
                 "(use the dt of the consensus run, e.g. 0.35).")
    dt = float(proj.density_threshold)
    dt_s = _dt_str(dt)

    if "output_dir" not in proj:
        sys.exit("ERROR: pass +projection.output_dir=<path>.")

    print(f"Projecting onto cNMF run: {run_dir}")
    print(f"  K={K}, density_threshold={dt}")

    # --- 1. Load HVG list and consensus spectra W -------------------------
    hvg_file = run_dir / "cnmf.overdispersed_genes.txt"
    hvg = pd.read_csv(hvg_file, header=None)[0].astype(str).tolist()
    print(f"  Loaded {len(hvg)} overdispersed genes")

    spectra_path = run_dir / f"cnmf.spectra.k_{K}.dt_{dt_s}.consensus.txt"
    if not spectra_path.exists():
        sys.exit(f"ERROR: consensus spectra not found at {spectra_path}")
    spectra = pd.read_csv(spectra_path, sep="\t", index_col=0)
    spectra.columns = spectra.columns.astype(str)

    # Spectra cover only the HVG set; align column order to the HVG list.
    missing_in_spectra = [g for g in hvg if g not in spectra.columns]
    if missing_in_spectra:
        sys.exit(f"ERROR: {len(missing_in_spectra)} HVGs missing from spectra TSV "
                 f"({missing_in_spectra[:5]} ...) — incompatible run state.")
    spectra = spectra[hvg]
    W = spectra.values.astype(float)         # (K, n_hvg)
    if W.shape[0] != K:
        print(f"  NOTE: spectra row count {W.shape[0]} != K={K}; using as-is")

    # --- 2. Load training counts → cNMF's per-gene divisor ------------------
    import scanpy as sc
    train_path = run_dir / "counts_for_cnmf.h5ad"
    if not train_path.exists():
        sys.exit(f"ERROR: training counts h5ad not found at {train_path}")
    train = sc.read_h5ad(train_path)
    X_train = train[:, hvg].X                      # raw counts, overdispersed genes, HVG order
    X_train = X_train.tocsr() if sparse.issparse(X_train) else np.asarray(X_train)
    gene_std = _gene_sd(X_train.astype(float))
    print(f"  Per-gene SD of the training counts (n_train={train.n_obs}; == cNMF's divisor)")
    del train, X_train

    # --- 3. Load and filter held-out cells --------------------------------
    raw_path = cfg.data.raw_path
    print(f"  Loading adata: {raw_path}")
    adata = sc.read_h5ad(raw_path)
    day_col = proj.get("day_column", cfg.data.get("day_column", "day"))
    if day_col not in adata.obs.columns:
        sys.exit(f"ERROR: day column '{day_col}' not in adata.obs")
    days = list(proj.days)
    new_mask = adata.obs[day_col].isin(days)
    adata_new = adata[new_mask].copy()
    if adata_new.n_obs == 0:
        sys.exit(f"ERROR: no cells matched {day_col} in {days}")
    print(f"  Held-out cells: {adata_new.n_obs} (day in {days})")

    # Drop zero-count cells (cnmf prepare does this too)
    layer_name, X_new = _pick_count_layer(adata_new)
    print(f"  Using count layer: {layer_name}")
    cell_sums = np.asarray(X_new.sum(axis=1)).ravel()
    keep_cells = cell_sums > 0
    if (~keep_cells).sum():
        print(f"  Removing {(~keep_cells).sum()} zero-count cells")
        adata_new = adata_new[keep_cells].copy()
        X_new = X_new[keep_cells]

    # Subset/reorder to HVG genes; zero-fill any HVG missing from adata
    var_in_order = adata_new.var_names.astype(str).tolist()
    var_pos = {g: i for i, g in enumerate(var_in_order)}
    present = [g for g in hvg if g in var_pos]
    missing = [g for g in hvg if g not in var_pos]
    if missing:
        print(f"  WARNING: {len(missing)}/{len(hvg)} HVGs absent from held-out "
              f"adata — zero-filled. First 5: {missing[:5]}")

    X_new_csc = X_new.tocsc() if sparse.issparse(X_new) else sparse.csc_matrix(X_new)
    X_full = sparse.lil_matrix((adata_new.n_obs, len(hvg)), dtype=float)
    for j, g in enumerate(hvg):
        if g in var_pos:
            X_full[:, j] = X_new_csc[:, var_pos[g]]
    X_full = X_full.tocsr()

    # --- 4. Apply cNMF's normalization: raw counts / training per-gene SD ----
    X_norm = X_full.toarray() / gene_std

    # --- 5. NNLS projection per cell --------------------------------------
    n_cells, n_hvg = X_norm.shape
    K_actual = W.shape[0]
    H = np.zeros((n_cells, K_actual), dtype=float)
    residuals = np.zeros(n_cells, dtype=float)
    Wt = W.T  # (n_hvg, K)
    print(f"  Running NNLS for {n_cells} cells × K={K_actual}")
    for i in range(n_cells):
        h, r = nnls(Wt, X_norm[i])
        H[i] = h
        residuals[i] = r
        if (i + 1) % 1000 == 0:
            print(f"    {i + 1}/{n_cells}")
    row_sums = H.sum(axis=1, keepdims=True)
    row_sums[row_sums == 0] = 1.0
    H_norm = H / row_sums

    prog_names = [f"program_{i}" for i in range(K_actual)]
    usage_new = pd.DataFrame(H_norm, index=adata_new.obs_names, columns=prog_names)
    print(f"  Median NNLS residual: {np.median(residuals):.4g}")

    # --- 6. Concatenate with original usage TSV ---------------------------
    usage_orig_path = run_dir / f"usage.k_{K}.dt_{dt_s}.tsv"
    if not usage_orig_path.exists():
        sys.exit(f"ERROR: original usage TSV not found at {usage_orig_path}")
    usage_orig = pd.read_csv(usage_orig_path, sep="\t", index_col=0)

    overlap = usage_orig.index.intersection(usage_new.index)
    if len(overlap):
        sys.exit(f"ERROR: {len(overlap)} barcodes already exist in original usage TSV "
                 f"(first 5: {list(overlap[:5])}) — refusing to overwrite.")

    # Match column names with original TSV's column names
    if list(usage_new.columns) != list(usage_orig.columns):
        if len(usage_new.columns) == len(usage_orig.columns):
            usage_new.columns = usage_orig.columns
        else:
            sys.exit(f"ERROR: column count mismatch ({len(usage_new.columns)} vs "
                     f"{len(usage_orig.columns)})")

    usage_ext = pd.concat([usage_orig, usage_new], axis=0)

    # --- 7. Write extended TSV + symlinks ---------------------------------
    new_dir = Path(proj.output_dir) / name
    new_dir.mkdir(parents=True, exist_ok=True)

    usage_out = new_dir / f"usage.k_{K}.dt_{dt_s}.tsv"
    usage_ext.to_csv(usage_out, sep="\t")
    print(f"\nWrote extended usage: {usage_out}")
    print(f"  shape={usage_ext.shape} ({len(usage_orig)} original + {len(usage_new)} projected)")

    for fn in [
        f"loadings.k_{K}.dt_{dt_s}.tsv",
        "best_k.txt",
        f"top_genes.k_{K}.dt_{dt_s}.tsv",
        f"spectra_scores.k_{K}.dt_{dt_s}.tsv",
        "cnmf.k_selection_stats.df.npz",
    ]:
        src = run_dir / fn
        if not src.exists():
            print(f"  Skip symlink (missing): {fn}")
            continue
        link = new_dir / fn
        if link.is_symlink() or link.exists():
            link.unlink()
        link.symlink_to(src.resolve())
        print(f"  Symlinked: {fn}")

    audit = pd.DataFrame({
        "barcode":      usage_new.index,
        "day":          adata_new.obs[day_col].values,
        "perturbation": (adata_new.obs["perturbation"].values
                         if "perturbation" in adata_new.obs.columns
                         else np.array(["NA"] * n_cells)),
        "residual":     residuals,
    })
    audit_out = new_dir / "projected_cells.tsv"
    audit.to_csv(audit_out, sep="\t", index=False)
    print(f"  Wrote audit log: {audit_out}")
    print("\nDone.")


if __name__ == "__main__":
    main()
