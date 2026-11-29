"""Cell 3 — the check that decides the project.

`benchmarks/day1_gpu_benchmark.md` calls this the pass condition:
**ipSAE emitted directly, or a PAE matrix plus chain assignments** so ipSAE
can be computed. If neither holds for any model in the stack, `PROTOCOL.md`
§7.1 has no input and the plan changes before Day 2 -- that is a result, not an
obstacle to work around.

Boltz lives in the Python 3.12 environment cell 2 created, not in the image's
own interpreter, so this cell inspects it by running that environment's
Python. If cell 2 was not run, it falls back to the current interpreter.

Record what the model *emits*, not whether it "has confidence". Accelerator on
from here.
"""

import subprocess
import sys
from pathlib import Path

NOT_IMPORTABLE = 3  # exit status the probe uses when boltz will not import
WANTED = ("ipsae", "pae", "ptm", "iptm", "plddt", "chain")

_WORKING = Path("/kaggle/working")
_BASE = _WORKING if _WORKING.is_dir() else Path.cwd()
VENV_PYTHON = _BASE / "boltz-venv" / "bin" / "python"

#: Runs inside the environment that has Boltz. Prints; never raises.
PROBE = """
import sys
WANTED = __WANTED__
try:
    import boltz
except ImportError as exc:
    print("boltz did not import:", exc)
    sys.exit(__CODE__)
print("boltz", getattr(boltz, "__version__", "unknown"))
import pathlib
root = pathlib.Path(boltz.__file__).parent
counts = {}
for path in sorted(root.rglob("*.py")):
    text = path.read_text(encoding="utf-8", errors="replace").lower()
    hits = {w: text.count(w) for w in WANTED if w in text}
    if hits:
        counts[str(path.relative_to(root))] = hits
for name, hits in counts.items():
    print(f"{name}: {hits}")
if not counts:
    print("nothing confidence-shaped anywhere in the package")
""".replace("__WANTED__", repr(WANTED)).replace("__CODE__", str(NOT_IMPORTABLE))


def main() -> int:
    python = VENV_PYTHON if VENV_PYTHON.exists() else Path(sys.executable)
    print("inspecting with", python, flush=True)
    result = subprocess.run([str(python), "-c", PROBE], check=False)
    if result.returncode == NOT_IMPORTABLE:
        print("That is the Day-1 answer for this model. Record it and try Protenix.")
        return 1
    if result.returncode:
        return result.returncode

    print("\nRecord in benchmarks/day1_gpu_benchmark.md, per model:")
    print("  metrics emitted | PAE matrix available | chain assignments available")
    return 0


if __name__ == "__main__":
    # A notebook renders `raise SystemExit` as a red traceback, which makes a
    # verdict look like a crash. Pasted into a cell this prints and stops; run
    # as a script it still exits with the status.
    _status = main()
    if _status and "IPython" not in sys.modules:
        raise SystemExit(_status)
