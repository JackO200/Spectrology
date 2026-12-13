"""Create compact local demo subsets from the downloaded public source tables."""
from __future__ import annotations

import csv
import json
from pathlib import Path

import h5py
import numpy as np

ROOT = Path(__file__).resolve().parents[1]


def make_norway_demo(source: Path) -> None:
    with source.open(encoding="utf-8-sig", newline="") as stream:
        rows = list(csv.DictReader(stream))
    species_order = ["Alchemilla_alpina", "Vaccinium_vitis_idea", "Achillea_millefolium", "Agrostis_capillaris"]
    wavelength_headers = [h for h in rows[0] if h.replace(".", "", 1).isdigit()]
    # Keep a broad, even sample of the full 338–2500 nm reflectance axis.
    picks = np.linspace(0, len(wavelength_headers) - 1, 36, dtype=int)
    kept_bands = [wavelength_headers[i] for i in picks]
    output = []
    for species in species_order:
        group = [r for r in rows if r["species"] == species]
        chosen = [group[round(i * (len(group) - 1) / 5)] for i in range(6)]
        for i, row in enumerate(chosen):
            output.append({
                "Sample_ID": f"{species}_{i + 1:02d}",
                "Class": species.replace("_", " "),
                **{f"{float(w):.1f} nm": row[w] for w in kept_bands},
            })
    dest = ROOT / "examples" / "pftc6-norway" / "norway-demo-data.js"
    dest.parent.mkdir(parents=True, exist_ok=True)
    payload = {"headers": list(output[0]), "rows": output}
    dest.write_text("window.SPECTROLOGY_NORWAY_DEMO=" + json.dumps(payload, separators=(",", ":")) + ";\n", encoding="utf-8")


def make_neon_demo(source: Path) -> None:
    dest = ROOT / "examples" / "scenes" / "neon_sjer_demo.h5"
    dest.parent.mkdir(parents=True, exist_ok=True)
    source_path = "/SJER/Reflectance/"
    with h5py.File(source, "r") as src, h5py.File(dest, "w") as out:
        src_group = src[source_path.rstrip("/")]
        group = out.create_group("SJER/Reflectance")
        for key, value in src_group.attrs.items():
            group.attrs[key] = value
        src_group.copy("Metadata", group)
        data = src_group["Reflectance_Data"]
        # Preserve the NEON band centers while reducing 500x500 to a 100x100 sample.
        crop = data[200:300, 200:300, :]
        attrs = dict(data.attrs)
        dset = group.create_dataset("Reflectance_Data", data=crop, compression="gzip", compression_opts=4, shuffle=True)
        for key, value in attrs.items():
            dset.attrs[key] = value
        dset.attrs["Dimensions"] = np.array([100, 100, crop.shape[2]], dtype=float)
        dset.attrs["dim"] = np.array([crop.shape[2], 100, 100], dtype=np.int32)
        dset.attrs["Spatial_Extent_meters"] = np.array([257700, 257800, 4112700, 4112800], dtype=float)
        # The source map-info tie point is top-left; move it 200 m east and south.
        cs = out["/SJER/Reflectance/Metadata/Coordinate_System"]
        info = cs["Map_Info"][0].decode("ascii")
        values = [v.strip() for v in info.split(",")]
        values[3], values[4] = "257700.00", "4112800.0"
        cs["Map_Info"][0] = ", ".join(values).encode("ascii")


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument("--norway-spectra", type=Path)
    parser.add_argument("--neon-h5", type=Path)
    args = parser.parse_args()
    if args.norway_spectra:
        make_norway_demo(args.norway_spectra)
    if args.neon_h5:
        make_neon_demo(args.neon_h5)
