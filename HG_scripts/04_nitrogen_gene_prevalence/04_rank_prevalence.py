#!/usr/bin/env python3
"""Rank existing carrier groups by MAG sample prevalence; no annotation or plotting.

Usage:
    python3 04_rank_prevalence.py \
        --project-dir /path/to/project_dir \
        --output-dir /path/to/output_dir \
        --catalog-run-dir /path/to/catalog_run_dir

Requirements:
    Python 3 and the scientific packages imported by this script.
"""

import argparse as _cli_argparse
import sys as _hg_sys
import os as _hg_os
from pathlib import Path as _hg_Path

def build_parser():
    parser = _cli_argparse.ArgumentParser(description='Rank existing carrier groups by MAG sample prevalence; no annotation or plotting.')
    parser.add_argument("--project-dir", required=True, help='Root of the original input project layout; does not select output locations.', metavar="PATH")
    parser.add_argument("--output-dir", required=True, help='Directory for this stage; resume stages also read existing files here.', metavar="PATH")
    parser.add_argument("--catalog-run-dir", required=True, help='Global catalog run directory containing catalog, reference and matrix subfolders.', metavar="PATH")
    return parser

_cli = build_parser().parse_args()



import csv
from collections import Counter
from pathlib import Path
from statistics import median

ROOT = _hg_Path(_cli.project_dir)
OUT = _hg_Path(_cli.output_dir)
GLOBAL = _hg_Path(_cli.catalog_run_dir)


def read(path):
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter='\t'))


def main():
    summary = read(OUT / 'representative_summary.tsv')
    metadata = {r['sample_id']: r for r in read(GLOBAL / 'inputs/samples.tsv')}
    presence = {r['sample_id']: r for r in read(GLOBAL / '05_matrices/sample_by_cluster_presence.tsv')}
    breadth = {r['sample_id']: r for r in read(GLOBAL / '05_matrices/sample_by_cluster_covered_fraction_raw.tsv')}
    abundance = {r['sample_id']: r for r in read(GLOBAL / '05_matrices/sample_by_cluster_trimmed_mean_filtered_proportions.tsv')}
    assert set(metadata) == set(presence) == set(breadth) == set(abundance)
    assert len(metadata) == 37
    locations = {r['site'] for r in metadata.values()}
    groups = [
        ('HDK', 'hdk_prevalence_ranking.tsv', [r for r in summary if r['confident_HDK_family_complement'] == 'True'], 21, 'SPC0077'),
        ('NrfA', 'nrfa_prevalence_ranking.tsv', [r for r in summary if r['nrfA_status'] == 'confident'], 61, 'SPC0350'),
    ]
    for label, filename, members, expected, focal in groups:
        assert len(members) == expected
        rows = []
        for member in members:
            spc = member['species_cluster_id']
            detected = [s for s in metadata if int(presence[s][spc]) == 1]
            assert set(detected) == {s for s in metadata if float(breadth[s][spc]) >= .60}
            assert len(detected) == int(member['detected_samples'])
            sites = sorted({metadata[s]['site'] for s in detected})
            rows.append(dict(
                prevalence_rank=0, species_cluster_id=spc,
                taxon_label=member['taxon_label'], gtdb_classification=member['gtdb_classification'],
                detected_samples=len(detected), total_samples=len(metadata),
                sample_prevalence_pct=round(100 * len(detected) / len(metadata), 4),
                detected_locations=len(sites), total_locations=len(locations),
                location_prevalence_pct=round(100 * len(sites) / len(locations), 4),
                locations=','.join(sites),
                median_detected_catalog_relative_abundance_pct=round(median(100 * float(abundance[s][spc]) for s in detected), 6) if detected else '',
                confident_gene_families=member['confident_gene_families'],
                partial_gene_families=member['partial_gene_families'],
                ambiguous_gene_families=member['ambiguous_gene_families'],
                adjacent_nifHDK=member['adjacent_nifHDK'], adjacent_nrfHA=member['adjacent_nrfHA'],
                HDK_subtype_note=member['HDK_subtype_note'], interpretation_note=member['interpretation_note'],
            ))
        rows.sort(key=lambda r: (-r['detected_samples'], r['species_cluster_id']))
        frequencies = Counter(r['detected_samples'] for r in rows)
        for row in rows:
            row['prevalence_rank'] = 1 + sum(other['detected_samples'] > row['detected_samples'] for other in rows)
            row['n_MAGs_tied_at_rank'] = frequencies[row['detected_samples']]
        with (OUT / filename).open('w', newline='') as handle:
            writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter='\t', lineterminator='\n')
            writer.writeheader(); writer.writerows(rows)
        print(label, 'n=', len(rows), 'total locations=', len(locations))
        print('Top 10:')
        for r in rows[:10]:
            print(r['prevalence_rank'], r['species_cluster_id'], r['taxon_label'], r['detected_samples'], r['detected_locations'], r['median_detected_catalog_relative_abundance_pct'])
        r = next(r for r in rows if r['species_cluster_id'] == focal)
        print('Focal:', r)
        print('Cutoff tie:', rows[9]['prevalence_rank'], 'includes', sum(r['prevalence_rank'] <= rows[9]['prevalence_rank'] for r in rows), 'MAGs')


if __name__ == '__main__':
    main()
