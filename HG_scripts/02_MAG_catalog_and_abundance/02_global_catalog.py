#!/usr/bin/env python3
"""Build the species catalog from dRep clusters and representative genomes.

Assign stable SPC IDs, copy the representative FASTAs, and record which
original MAGs belong to each cluster.

Usage:
    python3 02_global_catalog.py \
        --drep /path/to/drep \
        --validated /path/to/validated \
        --out /path/to/out

Requirements:
    pandas, dRep Cdb.csv/Wdb.csv, and representative FASTAs. The validated_mags.tsv
    manifest from 02_global_prepare.py supplies MAG IDs, provenance, quality,
    and the original and staged FASTA paths.
"""

import argparse
import shutil
import sys
from pathlib import Path


def build_parser():
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--drep",
        required=True,
        help="dRep output directory with cluster assignments and winners.",
    )
    parser.add_argument(
        "--validated",
        required=True,
        help="Validated MAG manifest from 02_global_prepare.py.",
    )
    parser.add_argument("--out", required=True, help="Directory for generated results.")
    return parser


if __name__ == "__main__" and any(flag in sys.argv[1:] for flag in ("--help", "-h")):
    build_parser().parse_args()

# Keep --help available without loading pandas.
import pandas as pd

parser = build_parser()
args = parser.parse_args()
output_dir = Path(args.out)
representatives_dir = output_dir / "representative_fastas"
representatives_dir.mkdir(parents=True, exist_ok=True)
drep_tables = Path(args.drep) / "data_tables"
cluster_assignments = pd.read_csv(drep_tables / "Cdb.csv")
cluster_winners = pd.read_csv(drep_tables / "Wdb.csv")
mag_manifest = pd.read_csv(args.validated, sep="\t")
mag_manifest["genome"] = mag_manifest.mag_id + ".fasta"
assert {"genome", "secondary_cluster"}.issubset(
    cluster_assignments.columns
), cluster_assignments.columns.tolist()
assert {"genome"}.issubset(cluster_winners.columns), cluster_winners.columns.tolist()
# Wdb contains one selected representative per secondary cluster.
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
clusters = cluster_assignments.groupby("secondary_cluster", sort=False)
assert all(
    len(set(cluster_winners.genome) & set(x.genome)) == 1 for _, x in clusters
), "Each cluster requires exactly one winner"
# Sort by representative MAG ID so the SPC numbering is reproducible.
cluster_reps = []
for secondary_cluster_id, members in clusters:
    winner = next(iter(set(cluster_winners.genome) & set(members.genome)))
    cluster_reps.append((str(secondary_cluster_id), winner))
cluster_reps.sort(key=lambda x: x[1])
cluster_ids = {
    secondary_cluster_id: f"SPC{i:04d}"
    for i, (secondary_cluster_id, _) in enumerate(cluster_reps, 1)
}
membership = cluster_assignments[["genome", "secondary_cluster"]].merge(
    mag_manifest, on="genome", validate="one_to_one"
)
membership["species_cluster_id"] = membership.secondary_cluster.map(
    lambda x: cluster_ids[str(x)]
)
winner_map = {
    secondary_cluster_id: winner for secondary_cluster_id, winner in cluster_reps
}
membership["representative_mag_id"] = membership.secondary_cluster.map(
    lambda x: winner_map[str(x)].removesuffix(".fasta")
)
assert len(membership) == len(mag_manifest)
membership["is_representative"] = membership.mag_id == membership.representative_mag_id
assert membership.groupby("species_cluster_id").is_representative.sum().eq(1).all()
membership = membership.sort_values(["species_cluster_id", "mag_id"])
membership[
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
].to_csv(output_dir / "mag_to_species_cluster.tsv", sep="\t", index=False)
for cluster, members in membership.groupby("species_cluster_id", sort=True):
    representative = members.loc[members.is_representative].iloc[0]
    shutil.copy2(representative.staged_fasta, representatives_dir / (cluster + ".fna"))

summary = (
    membership.groupby("species_cluster_id", sort=True)
    .agg(
        representative_mag_id=("representative_mag_id", "first"),
        n_original_mags=("mag_id", "size"),
        assembly_sites=("source_site", lambda x: ",".join(sorted(set(x)))),
    )
    .reset_index()
)
summary.to_csv(output_dir / "species_catalog.tsv", sep="\t", index=False)
with open(output_dir / "representative_paths.txt", "w") as handle:
    for fasta in sorted(representatives_dir.glob("*.fna")):
        handle.write(str(fasta.resolve()) + "\n")
assert (
    len(list(representatives_dir.glob("*.fna"))) == len(cluster_winners) == len(summary)
)
print(
    f"Catalog: {len(mag_manifest)} original MAGs -> {len(summary)} clusters; membership complete"
)
