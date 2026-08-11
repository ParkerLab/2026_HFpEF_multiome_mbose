#!/usr/bin/env python
"""
Stage 4, pass 1: build the RNA and ATAC AnnData objects, aggregate ATAC peaks
onto genes, and restrict both to the cells+genes they have in common.

This is "pass 1" because computing nearest neighbors for ATAC chromatin
smoothing (stage 6, seurat_WNN.R) needs the cell list this stage produces
(filtered_cells.txt, sct.coarse.txt) as *input* -- so the pipeline has to
stop here, run stages 5-6, then resume in
07_build_multiome_anndata_pass2.py. This script checkpoints its AnnData
objects to disk (adata_{rna,atac}.pass1.h5ad) so pass 2 doesn't have to
redo the expensive per-library STARsolo load and peak aggregation.

Run inside the multivelovae container:
  singularity shell -B /nfs:/nfs docker://ncarrut/multivelovae:20260404
  python rna_prep/03_build_multiome_anndata_pass1.py
"""

import csv
import glob
import gzip
import sys
from pathlib import Path

import anndata as ad
import matplotlib
import matplotlib.pyplot as plt
import multivelo as mv
import numpy as np
import pandas as pd
import scanpy as sc
import scvelo as scv
from scipy.io import mmread
from scipy.sparse import csr_matrix

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import config

matplotlib.rcParams["figure.dpi"] = 150
matplotlib.rcParams["pdf.fonttype"] = 42
matplotlib.rcParams["figure.facecolor"] = "white"
matplotlib.rcParams["axes.facecolor"] = "white"

PEAK_DIST = 5e5
MIN_CORR = 0.05


def _follow_link(path):
    """Resolve symlinks, then rewrite /gpfs/accounts to /scratch (both mounts
    point at the same storage on this cluster, but not every node has the
    /gpfs/accounts mount)."""
    real_path = Path(path).resolve()
    return str(real_path).replace("gpfs/accounts", "scratch")


def _mmread_auto(path):
    real_path = _follow_link(path)
    if real_path.endswith(".gz"):
        with gzip.open(real_path, "rb") as f:
            return mmread(f).tocsr()
    return mmread(real_path).tocsr()


def read_starsolo_velocyto(rna_dir, library, nuclei, hvg):
    """Load one library's spliced/unspliced counts from STARsolo+Velocyto
    output, restrict to QC-passing nuclei and variable genes, and compute
    moments for velocity estimation."""
    dir_path = f"{rna_dir}/{library}/{library}.Solo.out/Velocyto/raw"
    S = _mmread_auto(f"{dir_path}/spliced.mtx").T  # cells x genes
    U = _mmread_auto(f"{dir_path}/unspliced.mtx").T
    if S.shape != U.shape:
        raise ValueError(f"Shape mismatch: spliced {S.shape} vs unspliced {U.shape}")

    feat = pd.read_csv(_follow_link(f"{dir_path}/features.tsv"), sep="\t", header=None, dtype=str)
    if feat.shape[1] == 3:
        feat.columns = ["gene_id", "gene_name", "feature_type"]
    elif feat.shape[1] == 2:
        feat.columns = ["gene_id", "gene_name"]
        feat["feature_type"] = "Gene"
    else:
        raise ValueError("features.tsv must have 2 or 3 columns")

    bc = pd.read_csv(_follow_link(f"{dir_path}/barcodes.tsv"), sep="\t", header=None, dtype=str)[0].values
    if S.shape[0] != len(bc):
        raise ValueError(f"Cells mismatch: matrix has {S.shape[0]} rows, barcodes has {len(bc)}")
    if S.shape[1] != feat.shape[0]:
        raise ValueError(f"Genes mismatch: matrix has {S.shape[1]} cols, features has {feat.shape[0]}")

    adata = ad.AnnData(
        X=S,
        obs=pd.DataFrame(index=bc),
        var=pd.DataFrame(
            {
                "gene_id": feat["gene_id"].values,
                "gene_name": feat["gene_name"].values,
                "feature_type": feat["feature_type"].values,
            },
            index=feat["gene_name"].astype(str).values,
        ),
    )
    adata.layers["spliced"] = S
    adata.layers["unspliced"] = U

    keep = nuclei[nuclei["library"] == library]["rna"].tolist()
    rename = nuclei[nuclei["library"] == library].set_index("rna")[["barcodename"]].to_dict()["barcodename"]
    adata = adata[adata.obs_names.isin(keep), :].copy()
    adata.obs_names = [rename[x] for x in adata.obs_names]
    # a handful of duplicate gene names; keeping them makes the RNA/ATAC gene
    # intersection below ambiguous, so just drop them rather than uniquify
    adata = adata[:, ~adata.var_names.duplicated()].copy()

    scv.pp.normalize_per_cell(adata)
    adata = adata[adata.obs_names, adata.var_names.isin(hvg)].copy()

    counts_u = adata.layers["unspliced"].sum(1).A1
    counts_s = adata.layers["spliced"].sum(1).A1
    adata.obs["total_unspliced3"] = counts_u
    adata.obs["total_spliced3"] = counts_s
    adata.obs["log1p_total_unspliced3"] = np.log1p(counts_u)
    adata.obs["log1p_total_spliced3"] = np.log1p(counts_s)
    adata.obs["fraction_u3"] = counts_u / (counts_s + counts_u)

    sc.pp.log1p(adata)
    sc.pp.scale(adata)
    scv.pp.moments(adata, n_pcs=30, n_neighbors=30)
    adata.obs["total_Mu"] = adata.layers["Mu"].sum(1)
    adata.obs["total_Ms"] = adata.layers["Ms"].sum(1)
    return adata


def main():
    config.MULTIOME_DIR.mkdir(parents=True, exist_ok=True)

    nuclei = pd.read_csv(config.METADATA_CSV, index_col=0)
    nuclei["barcodename"] = nuclei["library"] + ".:" + nuclei["atac"]
    hvg = pd.read_csv(config.VARIABLE_GENES_TXT, header=None)[0].tolist()

    libraries = [Path(f).name for f in glob.glob(f"{config.STARSOLO_DIR}/*")]
    libraries = sorted(set(nuclei["library"]) & set(libraries))
    print(f"{len(libraries)} libraries: {libraries}")

    adatas = [read_starsolo_velocyto(config.STARSOLO_DIR, library, nuclei, hvg) for library in libraries]
    adata = ad.concat(adatas, label="library", keys=libraries, join="inner", index_unique=None)
    scv.pp.remove_duplicate_cells(adata)
    print(adata)

    adata_a = sc.read_h5ad(_follow_link(config.ARUSHI_ATAC_PEAK_MATRIX_H5AD))
    # cellbender's downstream helpers expect a `.A` alias for `.toarray()`
    csr_matrix.A = property(lambda self: self.toarray())

    adata_a, promoter_dict, enhancer_dict = mv.aggregate_peaks_10x(
        adata_a,
        str(config.ANNOTATIONS_TSV),
        str(config.LINKS_BEDPE),
        peak_dist=PEAK_DIST,
        min_corr=MIN_CORR,
        gene_body=True,
        return_dict=True,
    )

    xsum = adata_a.X.sum(1)
    vals = xsum.A1 if hasattr(xsum, "A1") else np.asarray(xsum).ravel()
    plt.figure(figsize=(6, 4))
    plt.hist(vals, bins=100, range=(0, 40000))
    plt.xlabel("UMIs per cell")
    plt.ylabel("Number of cells")
    plt.tight_layout()
    plt.savefig(config.MULTIOME_DIR / "atac_umis_per_cell_hist.png", dpi=300, bbox_inches="tight")
    plt.close()

    import json

    with open(config.MULTIOME_DIR / "atac_promoter_dict.json", "w") as f:
        json.dump(promoter_dict, f, indent=4)
    with open(config.MULTIOME_DIR / "atac_enhancer_dict.json", "w") as f:
        json.dump(enhancer_dict, f, indent=4)

    shared_nuclei = pd.Index(np.intersect1d(adata.obs_names, adata_a.obs_names))
    shared_genes = pd.Index(np.intersect1d(adata.var_names, adata_a.var_names))
    print(f"shared nuclei: {len(shared_nuclei)}, shared genes: {len(shared_genes)}")

    adata_rna = adata[shared_nuclei, shared_genes].copy()
    adata_atac = adata_a[shared_nuclei, shared_genes].copy()

    config.PREP_OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    with open(config.FILTERED_CELLS_TXT, "w", newline="") as f:
        csv.writer(f).writerows(adata_atac.obs_names.to_numpy()[:, None])

    nuclei["old_barcode"] = nuclei.index
    ordered_nuclei = nuclei.set_index("barcodename").loc[shared_nuclei]
    with open(config.SCT_COARSE_TXT, "w", newline="") as f:
        csv.writer(f).writerows(np.array(ordered_nuclei["sct.coarse"].values)[:, None])
    pd.Series(shared_nuclei).to_csv(config.SHARED_NUCLEI_CSV, index=False, header=False)

    adata_rna.obs["total_chromatin"] = adata_atac.X.sum(1).A1
    mv.tfidf_norm(adata_atac)

    adata_rna.write_h5ad(config.ADATA_RNA_PASS1_H5AD)
    adata_atac.write_h5ad(config.ADATA_ATAC_PASS1_H5AD)
    print(f"Pass 1 done. Now run stages 4-6 (atac_matrix + WNN), then 07_build_multiome_anndata_pass2.py.")


if __name__ == "__main__":
    main()
