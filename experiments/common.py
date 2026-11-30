"""Shared helpers for experiment scripts."""
import json
import pathlib

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"
FIGURES = RESULTS / "figures"
CHEM_ACC = 1.6e-3  # Hartree (~1 kcal/mol)


def save_json(name: str, data) -> pathlib.Path:
    RESULTS.mkdir(exist_ok=True)
    path = RESULTS / name

    def default(o):
        if isinstance(o, np.ndarray):
            return o.tolist()
        if isinstance(o, (np.floating, np.integer)):
            return o.item()
        raise TypeError(type(o))

    path.write_text(json.dumps(data, indent=1, default=default))
    print(f"wrote {path.relative_to(ROOT)}")
    return path


def load_json(name: str):
    return json.loads((RESULTS / name).read_text())


def dedupe(rows, key="r"):
    """Drop repeated bond lengths (keep the first). The phase-1 LiH grids
    contained 2.2 A twice because np.arange's float end point slipped in; the
    duplicate runs are identical (same seed), so analysis uses unique points."""
    seen, out = set(), []
    for x in rows:
        if x[key] not in seen:
            seen.add(x[key])
            out.append(x)
    return out
