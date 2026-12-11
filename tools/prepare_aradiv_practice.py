#!/usr/bin/env python3
"""Build a small, reproducible AraDiv CSV practice pair from the InDoRES records.

The source files are tab-separated, use decimal commas, and are distributed
under CC BY 4.0. Download them from the source DOI before running this script.
"""
from __future__ import annotations

import argparse
import csv
import random
from collections import defaultdict
from pathlib import Path

# Reproducible subset design: retain leaf nitrogen records and sample two plants
# from each of 80 accessions, stratifying accessions by group-mean nitrogen.
TRAIT_NAME = "leaf nitrogen content per leaf dry mass"
SAMPLE_COLUMN = "verbatimOccurrenceID"
ACCESSION_COLUMN = "X1001g_ID"
SEED = 2026
GROUPS = 80
REPLICATES_PER_GROUP = 2


def read_lnc(path: Path) -> dict[str, tuple[float, str]]:
    """Read the long-form trait export and index valid LNC records by plant ID."""
    rows: dict[str, tuple[float, str]] = {}
    with path.open(encoding="cp1252", newline="") as source:
        reader = csv.DictReader(source, delimiter="\t")
        for row in reader:
            if row["traitName"] != TRAIT_NAME or row["traitValue"] in {"", "NA"}:
                continue
            value = float(row["traitValue"].replace(",", "."))
            rows[row[SAMPLE_COLUMN]] = (value, row[ACCESSION_COLUMN])
    return rows


def main() -> None:
    """Select a seeded, balanced accession subset and write paired UTF-8 CSVs."""
    parser = argparse.ArgumentParser()
    parser.add_argument("--spectra", type=Path, required=True, help="InDoRES nirs_datarecord.txt")
    parser.add_argument("--traits", type=Path, required=True, help="InDoRES phenotypic_datarecord.txt")
    parser.add_argument("--output-dir", type=Path, default=Path("examples/aradiv"))
    args = parser.parse_args()

    lnc = read_lnc(args.traits)
    spectra_ids: list[str] = []
    accession_samples: dict[str, list[str]] = defaultdict(list)
    with args.spectra.open(encoding="cp1252", newline="") as source:
        reader = csv.DictReader(source, delimiter="\t")
        wavelengths = [name.removeprefix("X") for name in reader.fieldnames[1:]]
        for row in reader:
            sample_id = row[SAMPLE_COLUMN]
            if sample_id in lnc:
                spectra_ids.append(sample_id)
                accession_samples[lnc[sample_id][1]].append(sample_id)

    # Rank accessions by their mean response and divide ranks into five strata.
    # This spreads the practice subset across the response range without selecting plants by row order.
    group_values = {
        accession: sum(lnc[sample][0] for sample in ids) / len(ids)
        for accession, ids in accession_samples.items()
        if len(ids) >= REPLICATES_PER_GROUP
    }
    ordered = sorted(group_values, key=lambda accession: group_values[accession])
    bins: list[list[str]] = [[] for _ in range(5)]
    for rank, accession in enumerate(ordered):
        bins[min(4, rank * 5 // len(ordered))].append(accession)

    # A fixed RNG seed makes both the selected accessions and plant replicates repeatable.
    rng = random.Random(SEED)
    selected_groups: list[str] = []
    quota = GROUPS // len(bins)
    for group_bin in bins:
        rng.shuffle(group_bin)
        selected_groups.extend(group_bin[:quota])
    if len(selected_groups) < GROUPS:
        remaining = [g for g in ordered if g not in set(selected_groups)]
        rng.shuffle(remaining)
        selected_groups.extend(remaining[:GROUPS - len(selected_groups)])

    selected_ids: set[str] = set()
    for accession in selected_groups:
        selected_ids.update(rng.sample(accession_samples[accession], REPLICATES_PER_GROUP))

    # Write spectra and traits in matching ID order as compact UTF-8 comma-delimited files.
    args.output_dir.mkdir(parents=True, exist_ok=True)
    spectra_out = args.output_dir / "aradiv_spectra_practice.csv"
    traits_out = args.output_dir / "aradiv_traits_practice.csv"
    with args.spectra.open(encoding="cp1252", newline="") as source, spectra_out.open("w", encoding="utf-8", newline="") as target:
        reader = csv.DictReader(source, delimiter="\t")
        writer = csv.writer(target)
        writer.writerow([SAMPLE_COLUMN, *wavelengths])
        for row in reader:
            sample_id = row[SAMPLE_COLUMN]
            if sample_id not in selected_ids:
                continue
            reflectance = [value.replace(",", ".") for value in (row[f"X{wave}"] for wave in wavelengths)]
            writer.writerow([sample_id, *reflectance])

    with traits_out.open("w", encoding="utf-8", newline="") as target:
        writer = csv.writer(target)
        writer.writerow([SAMPLE_COLUMN, "accession_group", "leaf_nitrogen_pct"])
        for sample_id in spectra_ids:
            if sample_id not in selected_ids:
                continue
            value, accession = lnc[sample_id]
            writer.writerow([sample_id, f"accession_{accession}", f"{value:.8g}"])

    print(f"Wrote {len(selected_ids)} matched plants from {len(selected_groups)} accessions")
    print(f"Spectral bands: {len(wavelengths)} ({wavelengths[0]}–{wavelengths[-1]} nm)")
    print(f"{spectra_out}\n{traits_out}")


if __name__ == "__main__":
    main()
