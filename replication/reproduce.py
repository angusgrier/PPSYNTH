"""Quick replication: saved fits, design summaries, and theory calculations."""
from pathlib import Path
import os
import subprocess
import sys

HERE = Path(__file__).resolve().parent
OUT = HERE / "output"


def run(script, *args):
    print(f"\n=== {script} {' '.join(args)} ===", flush=True)
    subprocess.run([sys.executable, str(HERE / script), *args], cwd=OUT, check=True)


if __name__ == "__main__":
    OUT.mkdir(exist_ok=True)
    os.environ.update(MPLBACKEND="Agg", OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1")
    run("simulations/reproduce.py", "--out", str(OUT))
    for grid in ([], ["--refined"]):
        run("applications/replicate.py", "--from-saved", "--output", str(OUT), *grid)
    run("applications/tables.py", "--output", str(OUT))
    run("theory/draw_pooling.py")
    run("theory/block_example.py")
    run("theory/calculate_risk.py")
    run("theory/small_K/plot_gains.py")
    run("dispersion/dispersion.py")
    run("inference/validate.py")
    print(f"\nTables and plots written to {OUT}. See saved/ for Tables 2 and E.1 and Figure 5.")
