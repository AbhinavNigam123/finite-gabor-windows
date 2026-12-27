"""Run the arithmetic checks and independent numerical diagnostics.
Use an installed Python environment with NumPy and SciPy. This program neither
installs dependencies nor changes the evidence files. The Lean proof is separate.
"""
from pathlib import Path
import os, shutil, subprocess, sys, tempfile

src = Path(__file__).resolve().parent / "math"
groups = {
    "certificates": ("geometry", "finite_witness", "scalar7", "optimal25",
                     "verify_odd", "general", "even_checks", "gap", "even"),
    "constants": ("absolute",),
    "diagnostics": ("dense", "periods", "overlap"),
}
if not __debug__:
    raise SystemExit("Enable assertions. Do not use -O.")
if len(sys.argv) > 2 or (len(sys.argv) == 2 and sys.argv[1] not in groups):
    raise SystemExit("Usage: python -I -B verify.py [certificates|constants|diagnostics]")
env = dict(os.environ, OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1", OMP_NUM_THREADS="1")
runner = 'import runpy,sys; sys.path.insert(0, "."); runpy.run_path(sys.argv[1],run_name="__main__")'
with tempfile.TemporaryDirectory(prefix="finite-gabor-") as scratch:
    for s in src.glob("*.py"):
        shutil.copyfile(s, Path(scratch) / s.name)
    for group in sys.argv[1:] or groups:
        if group != "constants":
            import numpy, scipy
            print("Versions", sys.version.split()[0], numpy.__version__, scipy.__version__, flush=True)
        for name in groups[group]:
            print("Checking", name, flush=True)
            subprocess.run([sys.executable, "-I", "-B", "-c", runner, name + ".py"],
                           cwd=scratch, check=True, env=env)
        print(group, "finished successfully", flush=True)

