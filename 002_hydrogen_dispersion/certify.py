"""Run the independent full-space rational and finite-distance Arb certificates."""

if not __debug__:
    raise RuntimeError("Assertions required")
from pathlib import Path
from runpy import run_path

ROOT = Path(__file__).resolve().parent
for script in ("dipole.py", "finite.py"):
    run_path(str(ROOT / script), run_name="__main__")
print("CERTIFIED: H-H C6 in [6.4990267054005, 6.4990267056312]; fixed-density H2 gain at R=24,32,64 bohr")
