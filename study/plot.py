"""Rebuild Figures 1–6 from the public study checkpoints without a network connection."""

import argparse
import os
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent


def render(data, out, example):
    out.mkdir(exist_ok=True, parents=True)
    env = dict(os.environ, MRA_TABLES=str(data / "tables"), MRA_STAND=str(data / "stand_inputs"),
               MRA_EXAMPLE=str(example), MRA_PLOTS=str(out))
    for script in ("figure1", "site_panels", "fig4", "fig5", "fig6"):
        path = HERE / "plots" / (script + ".py")
        subprocess.run([sys.executable, "-B", "-X", "utf8", str(path)], env=env, check=True)
    for n in range(1, 7):
        for ext in ("png", "svg", "pdf"):
            path, = out.glob(f"Fig{n}_*.{ext}")
            if path.stat().st_size <= 1000:
                raise ValueError(f"Incomplete figure {path.name}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--data", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--example", type=Path, required=True,
                    help="Replayed directory from study/figure1_example.py")
    a = ap.parse_args()
    render(a.data.resolve(), a.out.resolve(), a.example.resolve())
