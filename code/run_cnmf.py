#!/usr/bin/env python
"""
run_cnmf.py — cNMF factorisation CLI for the SF3B1 prime-editing screen.

Follows the official cNMF workflow (Kotliar et al. 2019):
  prepare        : extract count matrix, write h5ad, call cNMF.prepare()
  factorize      : run one SLURM array worker (reads SLURM_ARRAY_TASK_ID)
  combine        : merge per-iteration results into single files per K
  k_selection    : run cNMF's built-in k_selection_plot() to compute
                   stability + reconstruction error and save the diagnostic plot
  consensus      : run consensus for a chosen K with density filtering
                   and show_clustering diagnostic

Config is loaded from conf/cnmf.yaml (Hydra).

Usage:
  python run_cnmf.py step=prepare
  python run_cnmf.py step=factorize          # inside SLURM array job
  python run_cnmf.py step=combine
  python run_cnmf.py step=k_selection
  python run_cnmf.py step=consensus consensus_k=90 density_threshold=0.3
"""

import os
import sys
from pathlib import Path

import hydra
import numpy as np
import pandas as pd
from omegaconf import DictConfig
from scipy import sparse

import matplotlib
matplotlib.use("Agg")


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

def _pick_count_layer(adata):
    """Return (layer_name, sparse_or_dense_matrix) for the first available raw count layer."""
    for name in ["raw_counts", "counts"]:
        if name in adata.layers:
            X = adata.layers[name]
            return name, (X.tocsr() if sparse.issparse(X) else sparse.csr_matrix(X))
    X = adata.X
    return "X", (X.tocsr() if sparse.issparse(X) else sparse.csr_matrix(X))


def _dt_str(density_threshold: float) -> str:
    return str(density_threshold).replace(".", "_")


# ---------------------------------------------------------------------------
# Step: prepare
# ---------------------------------------------------------------------------

def step_prepare(cfg: DictConfig):
    import anndata as ad
    import scanpy as sc
    from cnmf import cNMF

    output_dir = Path(cfg.paths.output_dir)
    name = cfg.name
    k_grid = list(cfg.k_grid)

    cnmf_name_dir = output_dir / name
    cnmf_name_dir.mkdir(parents=True, exist_ok=True)
    counts_h5ad_path = cnmf_name_dir / "counts_for_cnmf.h5ad"

    if counts_h5ad_path.exists():
        print(f"Counts h5ad already exists, skipping write: {counts_h5ad_path}")
    else:
        adata_path = cfg.data.raw_path
        print(f"Loading adata from: {adata_path}")
        adata = sc.read_h5ad(adata_path)
        print(f"  AnnData shape: {adata.shape}")

        # Optional day filtering
        days_filter = cfg.data.get("days", None)
        if days_filter is not None:
            day_col = cfg.data.get("day_column", "day")
            days_filter = list(days_filter)
            if day_col not in adata.obs.columns:
                sys.exit(f"ERROR: day_column '{day_col}' not found in adata.obs. "
                         f"Available columns: {list(adata.obs.columns)}")
            n_before = adata.n_obs
            adata = adata[adata.obs[day_col].isin(days_filter)].copy()
            print(f"  Day filter: {day_col} in {days_filter} → {adata.n_obs}/{n_before} cells kept")
            if adata.n_obs == 0:
                sys.exit(f"ERROR: no cells remain after filtering {day_col} to {days_filter}")

        layer_name, X_counts = _pick_count_layer(adata)
        print(f"  Using layer: {layer_name}")

        # Sanity check: raw integer counts
        sample = X_counts[:100].toarray()
        if not (sample == sample.astype(int)).all():
            print("  WARNING: count layer contains non-integers — may not be raw counts")
        if sample.min() < 0:
            print("  WARNING: count layer contains negative values")

        # Filter out cells/genes with 0 total counts (cNMF requirement)
        cell_counts = np.asarray(X_counts.sum(axis=1)).ravel()
        gene_counts = np.asarray(X_counts.sum(axis=0)).ravel()
        cell_mask = cell_counts > 0
        gene_mask = gene_counts > 0
        n_cells_removed = (~cell_mask).sum()
        n_genes_removed = (~gene_mask).sum()
        if n_cells_removed > 0 or n_genes_removed > 0:
            print(f"  Removing {n_cells_removed} zero-count cells, {n_genes_removed} zero-count genes")
            X_counts = X_counts[cell_mask][:, gene_mask]
            obs_names = adata.obs_names[cell_mask]
            var_names = adata.var_names[gene_mask]
        else:
            obs_names = adata.obs_names
            var_names = adata.var_names

        counts_adata = ad.AnnData(
            X=X_counts.astype(float),
            obs=pd.DataFrame(index=obs_names),
            var=pd.DataFrame(index=var_names),
        )
        counts_adata.write_h5ad(str(counts_h5ad_path))
        print(f"  Wrote counts h5ad: {counts_h5ad_path}  shape={counts_adata.shape}")
        del adata, counts_adata

    print(f"\ncNMF prepare: K_grid={k_grid}, n_iter={cfg.n_iter}, "
          f"n_hvg={cfg.n_hvg}, seed={cfg.seed}, max_NMF_iter={cfg.max_iter}")
    cnmf_obj = cNMF(output_dir=str(output_dir), name=name)
    cnmf_obj.prepare(
        counts_fn=str(counts_h5ad_path),
        components=k_grid,
        n_iter=cfg.n_iter,
        seed=cfg.seed,
        num_highvar_genes=cfg.n_hvg,
        max_NMF_iter=cfg.max_iter,
    )
    print("prepare complete.")


# ---------------------------------------------------------------------------
# Step: factorize
# ---------------------------------------------------------------------------

def step_factorize(cfg: DictConfig):
    from cnmf import cNMF

    slurm_id = os.environ.get("SLURM_ARRAY_TASK_ID")
    slurm_count = os.environ.get("SLURM_ARRAY_TASK_COUNT")

    if slurm_id is not None and slurm_count is not None:
        worker_i = int(slurm_id)
        total_workers = int(slurm_count)
    else:
        worker_i = 0
        total_workers = 1
        print("No SLURM env detected — running as single local worker.")

    print(f"factorize: worker_i={worker_i}, total_workers={total_workers}")
    cnmf_obj = cNMF(output_dir=str(cfg.paths.output_dir), name=cfg.name)
    cnmf_obj.factorize(worker_i=worker_i, total_workers=total_workers)
    print("factorize complete.")


# ---------------------------------------------------------------------------
# Step: combine
# ---------------------------------------------------------------------------

def step_combine(cfg: DictConfig):
    from cnmf import cNMF

    output_dir = Path(cfg.paths.output_dir)
    name = cfg.name

    cnmf_obj = cNMF(output_dir=str(output_dir), name=name)

    print("Combining factorization runs...")
    cnmf_obj.combine(skip_missing_files=True)
    print("combine complete.")


# ---------------------------------------------------------------------------
# Step: k_selection — use cNMF's built-in stability + error computation
# ---------------------------------------------------------------------------

def step_k_selection(cfg: DictConfig):
    from cnmf import cNMF

    output_dir = Path(cfg.paths.output_dir)
    name = cfg.name
    run_dir = output_dir / name

    cnmf_obj = cNMF(output_dir=str(output_dir), name=name)

    print("Running cNMF k_selection_plot()...")
    print("  This computes stability and reconstruction error for all K values.")
    cnmf_obj.k_selection_plot()

    # Check for outputs
    k_selection_png = run_dir / f"{name}.k_selection.png"
    k_selection_stats = run_dir / f"cnmf_tmp" / f"{name}.k_selection_stats.df.npz"

    if k_selection_png.exists():
        print(f"  Saved K selection plot: {k_selection_png}")
    else:
        k_selection_pdf = run_dir / f"{name}.k_selection.pdf"
        if k_selection_pdf.exists():
            print(f"  Saved K selection plot: {k_selection_pdf}")
        else:
            print("  WARNING: K selection plot not found in expected location")

    if k_selection_stats.exists():
        stats = np.load(str(k_selection_stats), allow_pickle=True)
        print(f"  Saved K selection stats: {k_selection_stats}")
        print(f"  Stats keys: {list(stats.keys())}")
    else:
        alt_stats = run_dir / f"{name}.k_selection_stats.df.npz"
        if alt_stats.exists():
            stats = np.load(str(alt_stats), allow_pickle=True)
            print(f"  Saved K selection stats: {alt_stats}")
            print(f"  Stats keys: {list(stats.keys())}")

    print("\nk_selection complete.")
    print("Inspect the plot, then run step=consensus with your chosen K:")
    print(f"  python run_cnmf.py step=consensus consensus_k=<K> density_threshold=2.0")
    print("  (first pass with threshold=2.0 to see density distribution,")
    print("   then rerun with a tighter threshold based on the clustergram)")


# ---------------------------------------------------------------------------
# Step: consensus — run for a specific K with density filtering + diagnostics
# ---------------------------------------------------------------------------

def step_consensus(cfg: DictConfig):
    from cnmf import cNMF

    output_dir = Path(cfg.paths.output_dir)
    name = cfg.name
    run_dir = output_dir / name

    consensus_k = cfg.get("consensus_k", None)
    if consensus_k is None:
        sys.exit("ERROR: must specify consensus_k. "
                 "E.g.: python run_cnmf.py step=consensus consensus_k=90")
    consensus_k = int(consensus_k)

    dt = cfg.density_threshold
    dt_s = _dt_str(dt)
    lns = cfg.local_neighborhood_size

    cnmf_obj = cNMF(output_dir=str(output_dir), name=name)

    # Delete stale density cache to force recomputation
    cnmf_tmp = run_dir / "cnmf_tmp"
    cache = cnmf_tmp / f"{name}.local_density_cache.k_{consensus_k}.merged.df.npz"
    if cache.exists():
        cache.unlink()
        print(f"Deleted stale density cache for K={consensus_k}")

    print(f"Running consensus: K={consensus_k}, density_threshold={dt}, "
          f"local_neighborhood_size={lns}, show_clustering=True")
    cnmf_obj.consensus(
        k=consensus_k,
        density_threshold=dt,
        local_neighborhood_size=lns,
        show_clustering=True,
    )
    print(f"Consensus complete for K={consensus_k}.")

    # Load results and save as TSVs for downstream analysis
    usage_out = run_dir / f"usage.k_{consensus_k}.dt_{dt_s}.tsv"
    loadings_out = run_dir / f"loadings.k_{consensus_k}.dt_{dt_s}.tsv"

    try:
        usage_norm, spectra_scores, gep_loadings, top_genes = cnmf_obj.load_results(
            K=consensus_k, density_threshold=dt
        )
        prog_names = [f"program_{i}" for i in range(consensus_k)]

        # Usage: cells x K (normalized, rows sum to 1)
        usage_df = usage_norm.copy()
        usage_df.columns = prog_names
        usage_df.to_csv(str(usage_out), sep="\t")
        print(f"Saved usage matrix: {usage_out}  shape={usage_df.shape}")

        # Loadings: programs x genes (TPM units, all genes — not just HVGs)
        loadings_df = gep_loadings.T.copy()
        loadings_df.index = prog_names
        loadings_df.to_csv(str(loadings_out), sep="\t")
        print(f"Saved loadings matrix: {loadings_out}  shape={loadings_df.shape}")

        # Spectra scores: programs x genes (z-score units)
        scores_out = run_dir / f"spectra_scores.k_{consensus_k}.dt_{dt_s}.tsv"
        scores_df = spectra_scores.T.copy()
        scores_df.index = prog_names
        scores_df.to_csv(str(scores_out), sep="\t")
        print(f"Saved spectra scores: {scores_out}  shape={scores_df.shape}")

        # Top genes per program
        top_genes_out = run_dir / f"top_genes.k_{consensus_k}.dt_{dt_s}.tsv"
        top_genes.to_csv(str(top_genes_out), sep="\t")
        print(f"Saved top genes: {top_genes_out}  shape={top_genes.shape}")

    except Exception as e:
        print(f"WARNING: load_results failed — {e}", file=sys.stderr)
        print("Consensus files were still saved by cNMF in the run directory.")

    # List output files
    print(f"\nOutput files in {run_dir}:")
    expected_files = [
        f"{name}.gene_spectra_tpm.k_{consensus_k}.dt_{dt_s}.txt",
        f"{name}.gene_spectra_score.k_{consensus_k}.dt_{dt_s}.txt",
        f"{name}.usages.k_{consensus_k}.dt_{dt_s}.consensus.txt",
        f"{name}.clustering.k_{consensus_k}.dt_{dt_s}.pdf",
    ]
    for fn in expected_files:
        fp = run_dir / fn
        if fp.exists():
            print(f"  OK: {fn}")
        else:
            print(f"  MISSING: {fn}")

    print(f"\nConsensus step complete for K={consensus_k}.")
    if dt >= 2.0:
        print("\nThis was run with permissive threshold (dt>=2.0).")
        print("Inspect the clustergram and density histogram, then rerun with a tighter threshold:")
        print(f"  python run_cnmf.py step=consensus consensus_k={consensus_k} density_threshold=0.2")

    # Write best_k.txt so downstream notebooks can find it
    best_k_path = run_dir / "best_k.txt"
    best_k_path.write_text(str(consensus_k) + "\n")
    print(f"Wrote best_k.txt: {best_k_path}")


# ---------------------------------------------------------------------------
# Entry point
# ---------------------------------------------------------------------------

@hydra.main(version_base=None, config_path="conf", config_name="cnmf")
def main(cfg: DictConfig) -> None:
    step = cfg.step
    print(f"run_cnmf.py  step={step}  output_dir={cfg.paths.output_dir}  name={cfg.name}")
    print(f"  k_grid={list(cfg.k_grid)}  n_iter={cfg.n_iter}  n_hvg={cfg.n_hvg}  seed={cfg.seed}")
    print(f"  density_threshold={cfg.density_threshold}  "
          f"local_neighborhood_size={cfg.local_neighborhood_size}")

    if step == "prepare":
        step_prepare(cfg)
    elif step == "factorize":
        step_factorize(cfg)
    elif step == "combine":
        step_combine(cfg)
    elif step == "k_selection":
        step_k_selection(cfg)
    elif step == "consensus":
        step_consensus(cfg)
    else:
        sys.exit(f"ERROR: unknown step '{step}'. "
                 f"Must be: prepare | factorize | combine | k_selection | consensus")


if __name__ == "__main__":
    main()
