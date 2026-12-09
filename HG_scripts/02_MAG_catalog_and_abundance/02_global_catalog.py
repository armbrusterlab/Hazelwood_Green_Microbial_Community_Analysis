#!/usr/bin/env python3
"""Assign stable SPC identifiers from dRep secondary clusters and winners, copy
    representative FASTAs, and write catalog and MAG-membership tables.

Usage:
    python3 02_global_catalog.py \
        --drep /path/to/drep \
        --validated /path/to/validated \
        --out /path/to/out

Requirements:
    pandas; dRep Cdb.csv/Wdb.csv and representative FASTAs, plus validated_mags.tsv from
    02_global_prepare.py with MAG IDs, provenance, quality and original/staged FASTA paths.
"""

import argparse
import sys
import os
from pathlib import Path

def build_parser():
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--drep",
        required=True,
        help="dRep output directory with cluster assignments and winners.",
    )
    parser.add_argument(
        "--validated", required=True, help="Validated MAG manifest from 02_global_prepare.py."
    )
    parser.add_argument("--out", required=True, help="Directory for generated results.")
    return parser

if __name__ == "__main__" and any(flag in sys.argv[1:] for flag in ("--help", "-h")):
    build_parser().parse_args()



# Configuration: external resources and original input/output locations.
# Other input/output paths are supplied through the existing command-line arguments.

import argparse
from pathlib import Path
import pandas as pd
import shutil

parser = build_parser()
args = parser.parse_args()
out = Path(args.out)
reps = out / "representative_fastas"
reps.mkdir(parents=True, exist_ok=True)
tables = Path(args.drep) / "data_tables"
cluster_assignments = pd.read_csv(tables / "Cdb.csv")
cluster_winners = pd.read_csv(tables / "Wdb.csv")
mag_manifest = pd.read_csv(args.validated, sep="\t")
mag_manifest["genome"] = mag_manifest.mag_id + ".fasta"
assert {"genome", "secondary_cluster"}.issubset(
    cluster_assignments.columns
), cluster_assignments.columns.tolist()
assert {"genome"}.issubset(cluster_winners.columns), cluster_winners.columns.tolist()
# dRep Wdb: each row represents the selected winner for one secondary cluster.
assert cluster_assignments.genome.is_unique and cluster_winners.genome.is_unique
cluster_assignments["genome"] = cluster_assignments.genome.map(
    lambda x: Path(str(x)).name
)
cluster_winners["genome"] = cluster_winners.genome.map(lambda x: Path(str(x)).name)
assert set(cluster_assignments.genome) == set(
    mag_manifest.genome
), f"Not all 483 genomes clustered; missing {set(mag_manifest.genome)-set(cluster_assignments.genome)}"
assert set(cluster_winners.genome).issubset(set(cluster_assignments.genome))
assert not cluster_assignments.duplicated(["secondary_cluster", "genome"]).any()
assert cluster_assignments.secondary_cluster.notna().all()
bycluster = cluster_assignments.groupby("secondary_cluster", sort=False)
assert all(
    len(set(cluster_winners.genome) & set(x.genome)) == 1 for _, x in bycluster
), "Each cluster requires exactly one winner"
# Make IDs deterministic based on sorted representative original MAG ID.
cluster_reps = []
for secondary_cluster_id, part in bycluster:
    winner = next(iter(set(cluster_winners.genome) & set(part.genome)))
    cluster_reps.append((str(secondary_cluster_id), winner))
cluster_reps.sort(key=lambda x: x[1])
idmap = {
    secondary_cluster_id: f"SPC{i:04d}"
    for i, (secondary_cluster_id, _) in enumerate(cluster_reps, 1)
}
assign = cluster_assignments[["genome", "secondary_cluster"]].merge(
    mag_manifest, on="genome", validate="one_to_one"
)
assign["species_cluster_id"] = assign.secondary_cluster.map(lambda x: idmap[str(x)])
winner_map = {secondary_cluster_id: w for secondary_cluster_id, w in cluster_reps}
assign["representative_mag_id"] = assign.secondary_cluster.map(
    lambda x: winner_map[str(x)].removesuffix(".fasta")
)
assert len(assign) == len(mag_manifest)
assign["is_representative"] = assign.mag_id == assign.representative_mag_id
assert assign.groupby("species_cluster_id").is_representative.sum().eq(1).all()
assign = assign.sort_values(["species_cluster_id", "mag_id"])
assign[
    [
        "mag_id",
        "source_site",
        "species_cluster_id",
        "representative_mag_id",
        "is_representative",
        "completeness",
        "contamination",
        "original_fasta",
        "secondary_cluster",
    ]
].to_csv(out / "mag_to_species_cluster.tsv", sep="\t", index=False)
for cluster, part in assign.groupby("species_cluster_id", sort=True):
    win = part.loc[part.is_representative].iloc[0]
    shutil.copy2(win.staged_fasta, reps / (cluster + ".fna"))
summary = (
    assign.groupby("species_cluster_id", sort=True)
    .agg(
        representative_mag_id=("representative_mag_id", "first"),
        n_original_mags=("mag_id", "size"),
        assembly_sites=("source_site", lambda x: ",".join(sorted(set(x)))),
    )
    .reset_index()
)
summary.to_csv(out / "species_catalog.tsv", sep="\t", index=False)
with open(out / "representative_paths.txt", "w") as f:
    for file in sorted(reps.glob("*.fna")):
        f.write(str(file.resolve()) + "\n")
assert len(list(reps.glob("*.fna"))) == len(cluster_winners) == len(summary)
print(
    f"Catalog: {len(mag_manifest)} original MAGs -> {len(summary)} clusters; membership complete"
)
