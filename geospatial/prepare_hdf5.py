"""Prepare large GDAL-readable HDF5/NetCDF raster subdatasets for Spectrology.

This small command-line utility deliberately streams source data by raster
windows. It does not load a complete hyperspectral cube into RAM. The output
is a tiled GeoTIFF with its CRS, affine transform, nodata value, dataset tags,
and per-band descriptions/tags retained where GDAL exposes them.

Usage examples are in geospatial/README.md. HDF5 products that GDAL cannot
expose as raster subdatasets need a sensor-specific reader (for example
HyTools, h5py, or netCDF4) before they can be prepared by this utility.
"""

from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path

try:
    from affine import Affine
    import numpy as np
    import rasterio
    from rasterio.enums import Resampling
    from rasterio.windows import Window, from_bounds
except ImportError as exc:  # pragma: no cover - exercised by the CLI user
    raise SystemExit(
        "Rasterio is not installed. Install the optional tools with:\n"
        "  python -m pip install -r geospatial/requirements.txt"
    ) from exc


def list_subdatasets(path: Path) -> list[str]:
    """Return raster subdataset identifiers advertised by GDAL."""
    try:
        with rasterio.open(path) as root:
            return list(root.subdatasets)
    except rasterio.errors.RasterioIOError:
        return []


def choose_dataset(path: Path, selector: str | None) -> str | Path:
    """Resolve a 1-based subdataset index or accept an explicit GDAL URI."""
    subdatasets = list_subdatasets(path)
    if selector:
        if selector.isdecimal():
            index = int(selector) - 1
            if not 0 <= index < len(subdatasets):
                raise ValueError(f"Subdataset number must be between 1 and {len(subdatasets)}.")
            return subdatasets[index]
        return selector
    if subdatasets:
        print("GDAL subdatasets found:", file=sys.stderr)
        for index, name in enumerate(subdatasets, 1):
            print(f"  {index}: {name}", file=sys.stderr)
        raise ValueError("Choose a subdataset with --subdataset NUMBER or provide its GDAL name.")
    return path


def clipped_window(src, bounds: tuple[float, float, float, float] | None) -> Window:
    """Return the whole image or a pixel window clipped to map bounds."""
    if bounds is None:
        return Window(0, 0, src.width, src.height)
    if src.crs is None:
        raise ValueError("The selected HDF5 subdataset has no CRS; --bounds cannot be used safely.")
    requested = from_bounds(*bounds, transform=src.transform).round_offsets().round_lengths()
    full = Window(0, 0, src.width, src.height)
    try:
        result = requested.intersection(full)
    except Exception as exc:
        raise ValueError("The requested bounds do not intersect the raster.") from exc
    if result.width <= 0 or result.height <= 0:
        raise ValueError("The requested bounds do not intersect the raster.")
    return result


def write_windowed(source, output: Path, indexes: list[int], crop: Window, factor: int,
                   resampling_name: str | None = None, progress_callback=None) -> dict:
    """Write a cropped/decimated raster in bounded 256-pixel output windows."""
    out_width = max(1, math.ceil(crop.width / factor))
    out_height = max(1, math.ceil(crop.height / factor))
    scale_x, scale_y = crop.width / out_width, crop.height / out_height
    transform = source.window_transform(crop) * Affine.scale(scale_x, scale_y)
    profile = source.profile.copy()
    profile.update(
        driver="GTiff",
        width=out_width,
        height=out_height,
        count=len(indexes),
        transform=transform,
        tiled=True,
        blockxsize=256,
        blockysize=256,
        compress="deflate",
        predictor=3 if source.dtypes[indexes[0] - 1].startswith("float") else 2,
        BIGTIFF="IF_SAFER",
    )
    # Some source formats expose creation options that do not apply to GeoTIFF.
    for key in ("interleave", "photometric", "nbits", "blockysize", "blockxsize"):
        profile.pop(key, None)
    profile.update(tiled=True, blockxsize=256, blockysize=256)

    output.parent.mkdir(parents=True, exist_ok=True)
    chosen_resampling = resampling_name or ("nearest" if factor == 1 else "average")
    resampling = getattr(Resampling, chosen_resampling)
    with rasterio.open(output, "w", **profile) as destination:
        destination.update_tags(**source.tags())
        destination.update_tags(
            CANOPY_SOURCE_WINDOW=json.dumps(
                {"column": crop.col_off, "row": crop.row_off, "width": crop.width, "height": crop.height}
            ),
            CANOPY_DECIMATION_FACTOR=str(factor),
            CANOPY_RESAMPLING=resampling.name,
        )
        for out_band, source_band in enumerate(indexes, 1):
            description = source.descriptions[source_band - 1]
            if description:
                destination.set_band_description(out_band, description)
            tags = source.tags(source_band)
            if tags:
                destination.update_tags(out_band, **tags)
        # Limit each decoded hyperspectral chunk to roughly one million
        # band-pixels, even when the cube contains hundreds of bands.
        window_height = max(16, min(256, (1_000_000 // (256 * len(indexes)) // 16) * 16))
        tile_rows = math.ceil(out_height / window_height)
        tile_columns = math.ceil(out_width / 256)
        completed_windows = 0
        for row in range(0, out_height, window_height):
            for col in range(0, out_width, 256):
                height = min(window_height, out_height - row)
                width = min(256, out_width - col)
                source_window = Window(
                    crop.col_off + col * scale_x,
                    crop.row_off + row * scale_y,
                    min(width * scale_x, crop.width - col * scale_x),
                    min(height * scale_y, crop.height - row * scale_y),
                )
                block = source.read(
                    indexes=indexes,
                    window=source_window,
                    out_shape=(len(indexes), height, width),
                    resampling=resampling,
                    masked=True,
                )
                block_mask = np.ma.getmaskarray(block)
                fill_value = source.nodata if source.nodata is not None else 0
                destination.write(block.filled(fill_value), window=Window(col, row, width, height))
                if block_mask.any():
                    destination.write_mask((~np.any(block_mask, axis=0)).astype("uint8") * 255,
                                           window=Window(col, row, width, height))
                completed_windows += 1
                if progress_callback:
                    progress_callback(completed_windows, tile_rows * tile_columns)

        factors = [value for value in (2, 4, 8, 16) if min(out_width, out_height) // value >= 1]
        if factors:
            destination.build_overviews(factors, Resampling.average)
            destination.update_tags(ns="rio_overview", resampling="average")

    return {
        "output": str(output),
        "crs": str(source.crs) if source.crs else None,
        "bounds": list(source.window_bounds(crop)),
        "source_width": source.width,
        "source_height": source.height,
        "source_bands": source.count,
        "selected_bands_1_based": indexes,
        "crop_window": {"column": crop.col_off, "row": crop.row_off, "width": crop.width, "height": crop.height},
        "output_width": out_width,
        "output_height": out_height,
        "decimation_factor_requested": factor,
        "resampling": chosen_resampling,
        "output_transform": list(transform)[:6],
        "nodata": source.nodata,
    }


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Inspect or window-convert a GDAL-readable HDF5/NetCDF raster to tiled GeoTIFF."
    )
    parser.add_argument("input", type=Path, help="Local HDF5, NetCDF, or raster file")
    parser.add_argument("output", type=Path, nargs="?", help="Output tiled GeoTIFF path")
    parser.add_argument("--subdataset", help="GDAL subdataset number or full GDAL subdataset name")
    parser.add_argument("--bands", help="Comma-separated 1-based band list; default is every band")
    parser.add_argument("--bounds", nargs=4, type=float, metavar=("MINX", "MINY", "MAXX", "MAXY"),
                        help="Optional crop bounds in the input raster CRS")
    parser.add_argument("--factor", type=int, default=1,
                        help="Integer spatial decimation factor (default: 1, no decimation)")
    parser.add_argument("--resampling", choices=("nearest", "average", "bilinear"),
                        help="Output resampling; default is nearest at factor 1, average when decimating")
    parser.add_argument("--inspect", action="store_true", help="Print metadata and subdatasets, then exit")
    return parser.parse_args()


def main() -> int:
    args = parse_args()
    if not args.input.is_file():
        raise SystemExit(f"Input file does not exist: {args.input}")
    subdatasets = list_subdatasets(args.input)
    if args.inspect:
        info = {"input": str(args.input), "subdatasets": subdatasets}
        try:
            target = choose_dataset(args.input, args.subdataset)
            with rasterio.open(target) as src:
                info["selected"] = {
                    "width": src.width, "height": src.height, "bands": src.count,
                    "crs": str(src.crs) if src.crs else None,
                    "bounds": list(src.bounds), "dtype": list(src.dtypes),
                    "nodata": src.nodata, "descriptions": list(src.descriptions),
                    "tags": src.tags(),
                }
        except (ValueError, rasterio.errors.RasterioIOError) as exc:
            info["inspection_note"] = str(exc)
        print(json.dumps(info, indent=2, default=str))
        return 0
    if args.output is None:
        raise SystemExit("Provide OUTPUT.tif, or use --inspect to list HDF5 subdatasets.")
    if args.factor < 1:
        raise SystemExit("--factor must be a positive integer.")
    target = choose_dataset(args.input, args.subdataset)
    with rasterio.open(target) as source:
        indexes = [int(value) for value in args.bands.split(",")] if args.bands else list(range(1, source.count + 1))
        if not indexes or any(index < 1 or index > source.count for index in indexes):
            raise SystemExit(f"Bands must be between 1 and {source.count}.")
        bounds = tuple(args.bounds) if args.bounds else None
        crop = clipped_window(source, bounds)
        result = write_windowed(source, args.output, indexes, crop, args.factor, args.resampling)
    print(json.dumps(result, indent=2, default=str))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
