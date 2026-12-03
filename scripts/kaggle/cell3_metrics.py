"""Cell 3 — the check that decides the project.

`benchmarks/day1_gpu_benchmark.md` calls this the pass condition:
**ipSAE emitted directly, or a PAE matrix plus chain assignments** so ipSAE
can be computed. If neither holds for any model in the stack, `PROTOCOL.md`
§7.1 has no input and the plan changes before Day 2 -- that is a result, not an
obstacle to work around.

Boltz lives in the Python 3.12 environment cell 2 created, not in the image's
own interpreter, so this cell inspects it by running that environment's
Python. If no such environment exists, it falls back to the current
interpreter. If one exists but cannot run, it stops and says so: inspecting
the wrong interpreter would report "boltz did not import", which looks like a
verdict on Boltz and is not one.

Record what the model *emits*, not whether it "has confidence". Accelerator on
from here.
"""

import os
import subprocess
import sys
from pathlib import Path

NOT_IMPORTABLE = 3  # exit status the probe uses when boltz will not import
UNUSABLE_ENVIRONMENT = 4  # the environment is there but its Python cannot run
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


def unusable_reason(python: Path) -> str | None:
    """Say why an interpreter cannot be run, or return None if it can."""
    if not os.access(python, os.X_OK):
        return "it is present but not executable"
    try:
        probe = subprocess.run(
            [str(python), "--version"], capture_output=True, text=True, timeout=60, check=False
        )
    except (OSError, subprocess.TimeoutExpired) as exc:
        return f"it could not be started: {exc}"
    if probe.returncode:
        return f"it exited with status {probe.returncode} on --version"
    return None


def main() -> int:
    # A broken symlink does not "exist" but is still present, and present-but-
    # unusable is the case that must not fall through to the wrong interpreter.
    present = VENV_PYTHON.exists() or VENV_PYTHON.is_symlink()
    if present:
        reason = unusable_reason(VENV_PYTHON)
        if reason:
            print(f"The Boltz environment is there but cannot run: {reason}.")
            print("This says nothing about Boltz. It happens when the session restarts")
            print("between cell 2 and this cell, which changing the accelerator does.")
            print("Run cell 2 again in this session, then run this cell without")
            print("changing the accelerator.")
            return UNUSABLE_ENVIRONMENT
        python = VENV_PYTHON
    else:
        python = Path(sys.executable)
        print("No Boltz environment found, so the current interpreter is inspected.")
        print("If boltz does not import, run cell 2 first before drawing a conclusion.")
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
