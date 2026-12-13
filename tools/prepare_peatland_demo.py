#!/usr/bin/env python3
"""Build Spectrology's compact, attributed peatland species-comparison sample."""

from __future__ import annotations

import argparse
import csv
import json
from collections import Counter
from pathlib import Path


WAVELENGTHS = list(range(350, 2501, 50))
SPECIES_LABELS = {"Vaccinum_uliginosum": "Vaccinium uliginosum"}


def prepare(source: Path) -> dict[str, object]:
    with source.open(encoding="utf-8-sig", newline="") as handle:
        rows = csv.DictReader(list(handle)[2:])
        required = {"Species", "Side", "Quantity", "Site", "Country", "Date", "Sample_ID"}
        if not required.issubset(rows.fieldnames or []):
            raise ValueError("The source CSV does not have the documented peatland fields.")
        band_columns = [f"wl{wavelength}" for wavelength in WAVELENGTHS]
        if not set(band_columns).issubset(rows.fieldnames or []):
            raise ValueError("The source CSV is missing one or more 50 nm sample bands.")

        headers = [
            "Record_ID", "Species", "Source_Species", "Site", "Country", "Date",
            "Sample_ID", "Side", "Quantity", *[f"{wavelength} nm" for wavelength in WAVELENGTHS],
        ]
        data: list[dict[str, str]] = []
        identifiers: set[str] = set()
        for row in rows:
            if row["Quantity"] != "R" or row["Side"] != "Adaxial":
                continue
            record_id = f"{row['Site']}::{row['Sample_ID']}"
            if record_id in identifiers:
                raise ValueError(f"Site + sample ID is not unique: {record_id}")
            identifiers.add(record_id)
            species = SPECIES_LABELS.get(row["Species"], row["Species"].replace("_", " "))
            values = [row[column] for column in band_columns]
            if any(value == "" for value in values):
                raise ValueError(f"Missing spectral value in {record_id}")
            data.append(dict(zip(headers, [
                record_id, species, row["Species"], row["Site"], row["Country"], row["Date"],
                row["Sample_ID"], row["Side"], row["Quantity"], *values,
            ])))

    species_counts = Counter(row["Species"] for row in data)
    if len(data) != 144 or len(species_counts) != 16 or set(species_counts.values()) != {9}:
        raise ValueError(f"Expected 144 adaxial reflectance spectra from 16 species; got {len(data)} rows.")
    return {"headers": headers, "rows": data}


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("source", type=Path, help="Mendeley smoothed vascular-plant CSV")
    parser.add_argument("output", type=Path, help="Output JavaScript data module")
    args = parser.parse_args()
    dataset = prepare(args.source)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(
        "window.SPECTROLOGY_PEATLAND_DEMO="
        + json.dumps(dataset, ensure_ascii=False, separators=(",", ":"))
        + ";\n",
        encoding="utf-8",
    )
    print(f"Wrote {len(dataset['rows'])} labeled spectra across 16 species and 44 wavelength bands to {args.output}")


if __name__ == "__main__":
    main()
