"""Cell 8 — install ESMFold2 (the `esm` package) in its own Python 3.12 environment.

`esm` requires Python 3.12 or later and PyTorch 2.11 or later. A separate
environment keeps its PyTorch apart from the image's, and from Boltz's
environment in `boltz-venv`, so neither is disturbed.

No pipe, so each line appears as the installer produces it; an elapsed-time
prefix, so a stall is obvious; a log file, so the evidence survives a lost
browser connection; and a hard kill, so it cannot run for an hour saying
nothing (`BUILD_JOURNAL.md` ISSUE-027).

Safe to run again: an existing environment is replaced.

Accelerator off: installing needs no GPU.
"""

import shutil
import subprocess
import sys
import time
from pathlib import Path

KILL_AFTER_SECONDS = 1800
PYTHON_VERSION = "3.12"
PACKAGE = "esm"

_WORKING = Path("/kaggle/working")
_BASE = _WORKING if _WORKING.is_dir() else Path.cwd()
VENV = _BASE / "esm-venv"
LOG = _BASE / "esm_install.log"


def venv_python() -> Path:
    """Return the interpreter inside the environment this cell creates."""
    return VENV / "bin" / "python"


def stream(command: list[str], log: object, start: float) -> int:
    """Run a command, printing each line with an elapsed-time prefix.

    Returns the exit code, or 2 if the hard time limit was reached.
    """
    print(" ".join(command), flush=True)
    with subprocess.Popen(
        command,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
        bufsize=1,
    ) as proc:
        for line in proc.stdout or ():
            elapsed = time.monotonic() - start
            print(f"[{elapsed:6.0f}s] {line}", end="", flush=True)
            log.write(line)  # type: ignore[attr-defined]
            log.flush()  # type: ignore[attr-defined]
            if elapsed > KILL_AFTER_SECONDS:
                proc.kill()
                print(f"\nKILLED after {elapsed:.0f}s. The last line above is where it stopped.")
                return 2
        return proc.wait()


def main() -> int:
    start = time.monotonic()
    with LOG.open("w", encoding="utf-8") as log:
        if shutil.which("uv") is None:
            status = stream([sys.executable, "-m", "pip", "install", "--quiet", "uv"], log, start)
            if status:
                print(f"\nCould not install uv (exit {status}). Log: {LOG}")
                return status
        status = stream(
            ["uv", "venv", "--clear", "--python", PYTHON_VERSION, "--seed", str(VENV)],
            log,
            start,
        )
        if status:
            print(f"\nCould not create a Python {PYTHON_VERSION} environment. Log: {LOG}")
            return status
        status = stream(
            ["uv", "pip", "install", "--python", str(venv_python()), PACKAGE],
            log,
            start,
        )

    total = time.monotonic() - start
    print(f"\nexit code {status} after {total:.0f}s. Log: {LOG}")
    if status == 0:
        print(f"esm is in {VENV}. Cell 9 reads it from there.")
    else:
        print("The last line above is the value for benchmarks/gpu_benchmark.md.")
    return status


if __name__ == "__main__":
    # A notebook renders `raise SystemExit` as a red traceback, which makes a
    # verdict look like a crash. Pasted into a cell this prints and stops; run
    # as a script it still exits with the status.
    _status = main()
    if _status and "IPython" not in sys.modules:
        raise SystemExit(_status)
