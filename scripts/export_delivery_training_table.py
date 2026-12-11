"""Write ``data/delivery_training_targets.csv``: the 47 labelled targets BubbleBeat was fit on, in the interface a retrain reads.

    .venv/bin/python scripts/export_delivery_training_table.py          # needs the project's results (see final_model/live.py)
    .venv/bin/python scripts/export_delivery_training_table.py --check  # compare the committed file with a fresh build

One row per target of Mice 1-8 with a histology label: mouse, target, firing order, the end-of-target dose, the GFP+ and
total cell counts, and BubbleBeat's three causal features at the end of the target (``final_model/live.py``). The columns are
the contract of ``final_model/retrain.py`` (its docstring defines them); ``scripts/fit_delivery_model.py`` turns a table like
this into ``delivery_models.json`` without any other project data, and ``scripts/export_delivery_models.py`` builds the shipped
file's BubbleBeat entry from this very file, so the project and a lab refit go through the same code.

Floats are written with 17 significant digits, so the file reads back to the exact values the fit used.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))  # final_model is a top-level package of the repo, not an installed one

from final_model import live, retrain  # noqa: E402

OUT = ROOT / "data" / "delivery_training_targets.csv"


def build() -> pd.DataFrame:
    d, norm_stats = live.load()
    mu, sd = norm_stats["mu_u"][live.U_TRACK_COL], norm_stats["sd_u"][live.U_TRACK_COL]
    fs = retrain.FEATURE_SET_V1
    # the definition's constants are code (final_model/retrain.py); they must be what this build standardised with
    for got, want, name in ((mu, fs["mu_u"], "mu_u"), (sd, fs["sd_u"], "sd_u")):
        if got != want:
            raise SystemExit(f"{name}: the label-free norm stats give {got!r} but FEATURE_SET_V1 says {want!r}")
    for i, k in enumerate(("z7", "z8")):
        c = live.COMOD_COLS[i]
        for stat, key in ((norm_stats["mu_z"][c], f"mu_{k}"), (norm_stats["sd_z"][c], f"sd_{k}")):
            if stat != fs[key]:
                raise SystemExit(f"{key}: the label-free norm stats give {stat!r} but FEATURE_SET_V1 says {fs[key]!r}")
    return retrain.check_table(retrain.table_from_frame(d))


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--check", action="store_true", help="do not write; fail if the committed file differs from a fresh build")
    ap.add_argument("--out", type=Path, default=OUT)
    a = ap.parse_args()
    t = build()
    if a.check:
        old = retrain.read_table(a.out)
        same = old[list(retrain.TABLE_COLUMNS)].equals(t[list(retrain.TABLE_COLUMNS)])
        print(f"{a.out}: {'identical to a fresh build' if same else 'DIFFERS from a fresh build'} ({len(t)} rows)")
        return 0 if same else 1
    a.out.parent.mkdir(parents=True, exist_ok=True)
    retrain.write_table(t, a.out)
    back = retrain.read_table(a.out)
    if not back[list(retrain.TABLE_COLUMNS)].equals(t[list(retrain.TABLE_COLUMNS)]):
        raise SystemExit("the table did not read back exactly")
    print(f"wrote {a.out.relative_to(ROOT) if a.out.is_relative_to(ROOT) else a.out}: {len(t)} targets, "
          f"{t['mouse'].nunique()} mice ({retrain.mice_text(t['mouse'].unique())})")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
