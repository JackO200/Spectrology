"""Load one user-selected Spectrology pipeline and write its returned summary.

This is only an adapter: the selected script runs as a normal child Python
process under the same operating-system account as Spectrology Local. It is not a
security sandbox. See README.md before running code from another source.
"""

from __future__ import annotations

import importlib.util
import json
import sys
from pathlib import Path


def main() -> int:
    """Load ``run_spectrology(context)`` and persist a JSON-safe return value."""
    if len(sys.argv) != 4:
        raise SystemExit("Usage: runner.py SCRIPT INPUT_DIRECTORY OUTPUT_DIRECTORY")

    script_path, input_dir, output_dir = map(Path, sys.argv[1:])
    output_dir.mkdir(parents=True, exist_ok=True)
    manifest_path = input_dir / "run_manifest.json"
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    files = {path.name: path for path in input_dir.iterdir() if path.is_file()}

    spec = importlib.util.spec_from_file_location("spectrology_user_pipeline", script_path)
    if spec is None or spec.loader is None:
        raise RuntimeError("Spectrology could not load the selected Python script.")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    pipeline = getattr(module, "run_spectrology", None)
    if not callable(pipeline):
        raise RuntimeError("The script must define a callable run_spectrology(context) function.")

    context = {
        "run_id": manifest.get("created_at", "unknown"),
        "manifest": manifest,
        "manifest_path": manifest_path,
        "input_dir": input_dir,
        "output_dir": output_dir,
        "files": files,
    }
    result = pipeline(context)
    if result is not None:
        summary_path = output_dir / "custom_result.json"
        summary_path.write_text(
            json.dumps(result, ensure_ascii=False, indent=2, default=str, allow_nan=False),
            encoding="utf-8",
        )
    return 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except Exception as error:
        print(f"{type(error).__name__}: {error}", file=sys.stderr)
        raise SystemExit(1)
