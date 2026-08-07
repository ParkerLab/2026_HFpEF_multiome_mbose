#!/usr/bin/env python
"""
Stage 3b: consolidate arushiv's per-cluster bedpe link files into one
links_modified.bedpe, restricted to variable genes, in the peak-name format
MultiVelo's aggregate_peaks_10x expects
(<gene_peaktype><gene> instead of <peak><gene>).

Depends on annotations.py having already written annotations.tsv.

Run inside the multivelovae container:
  singularity exec -B /nfs:/nfs docker://ncarrut/multivelovae:20260404 \
    python rna_prep/02_prep_atac_links/bedpe.py
"""

import glob
import re
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
import config

files = glob.glob(str(config.ARUSHI_ATAC_LINKS_DIR / "*.bedpe"))
hvg = pd.read_csv(config.VARIABLE_GENES_TXT, header=None).iloc[:, 0].to_numpy()

df = pd.concat(
    [pd.read_csv(f, sep="\t", index_col=False, header=None) for f in files],
    ignore_index=True,
)
df[["peak", "gene"]] = df[6].str.extract(r"<(.+?)><(.+?)>")
df = df[df["gene"].isin(hvg)].reset_index(drop=True)

# deduplicate a peak/gene pair, preferring the promoter-type call (column 10
# holds peak_type_priority-equivalent significance/ordering info upstream;
# here we just need a stable sort key, so use column 10 as in the original)
df_dedup = (
    df.sort_values(["peak", "gene", 10])
    .drop_duplicates(subset=["peak", "gene"], keep="first")
    .drop(columns=["peak", "gene"])
    .reset_index(drop=True)
)

config.LINKS_BEDPE_RAW.parent.mkdir(parents=True, exist_ok=True)
df_dedup.to_csv(config.LINKS_BEDPE_RAW, sep="\t", index=False, header=False)

# --- Reformat peak names to <gene_peaktype><gene>, using annotations.tsv to
# --- look up whether each peak/gene pair is a promoter or distal contact.
annot = pd.read_csv(config.ANNOTATIONS_TSV, sep="\t")
peak_type_lookup = {(row["peak"], row["gene"]): row["peak_type"] for _, row in annot.iterrows()}


def reformat_name(name_field, peak_key, gene_name):
    match = re.findall(r"<([^>]+)>", name_field)
    if len(match) < 2:
        return name_field
    peak_type = peak_type_lookup.get((peak_key, gene_name), "distal")
    return f"<{gene_name}_{peak_type}><{gene_name}>"


with open(config.LINKS_BEDPE_RAW) as fin, open(config.LINKS_BEDPE, "w") as fout:
    for line in fin:
        line = line.strip()
        if not line:
            continue
        fields = line.split("\t")
        if len(fields) < 13:
            print(f"Skipping incomplete line: {line}")
            continue
        peak_key = f"{fields[0]}_{fields[1]}_{fields[2]}"
        gene_match = re.findall(r"<([^>]+)>", fields[6])
        gene_name = gene_match[1] if len(gene_match) >= 2 else ""
        fields[6] = reformat_name(fields[6], peak_key, gene_name)
        fout.write("\t".join(fields) + "\n")
