#!/usr/bin/env python
"""
Stage 3a: consolidate arushiv's per-cluster peak-gene annotation tables into
one deduplicated annotations.tsv (promoter annotation wins over distal for a
given peak/gene pair, since a peak that's a promoter for one cluster's calls
should stay a promoter everywhere).

Run inside the multivelovae container:
  singularity exec -B /nfs:/nfs docker://ncarrut/multivelovae:20260404 \
    python rna_prep/02_prep_atac_links/annotations.py
"""

import glob
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
import config

files = glob.glob(str(config.ARUSHI_ATAC_LINKS_DIR / "*.tsv"))
df = pd.concat([pd.read_csv(f, sep="\t") for f in files], ignore_index=True)

priority = {"promoter": 0, "distal": 1}
df["peak_type_priority"] = df["peak_type"].map(priority)

df_dedup = (
    df.sort_values(["peak", "gene", "peak_type_priority"])
    .drop_duplicates(subset=["peak", "gene"], keep="first")
    .drop(columns="peak_type_priority")
    .reset_index(drop=True)
)

config.ANNOTATIONS_TSV.parent.mkdir(parents=True, exist_ok=True)
df_dedup.to_csv(config.ANNOTATIONS_TSV, sep="\t", index=False)
