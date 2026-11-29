"""Cell 0 — what this notebook is running on, in seconds.

Paste the whole file into a Kaggle cell and run it. Run this one with the
**accelerator off**: it needs no GPU, and a GPU session spends the 30 h/week
quota at wall-clock rate whether or not the GPU is touched.

If the Python version is 3.13, carry on: cell 2 installs Boltz into its own
Python 3.12 environment, so the image's interpreter is never asked to build
Boltz's old numpy pin (`BUILD_JOURNAL.md` ISSUE-013).
"""

import importlib.metadata as md
import platform
import subprocess
import sys


def main() -> int:
    print("python  ", sys.version.replace("\n", " "))
    print("platform", platform.platform())

    try:
        gpu = subprocess.run(
            ["nvidia-smi", "--query-gpu=name,driver_version,memory.total", "--format=csv,noheader"],
            capture_output=True,
            text=True,
            timeout=30,
            check=False,
        ).stdout.strip()
    except (OSError, subprocess.SubprocessError) as exc:
        gpu = f"no GPU ({type(exc).__name__})"
    print("gpu     ", gpu or "no GPU attached")

    for package in ("torch", "numpy", "scipy", "biotite"):
        try:
            print(f"{package:9s}", md.version(package))
        except md.PackageNotFoundError:
            print(f"{package:9s}", "absent")

    if sys.version_info[:2] >= (3, 13):
        print("\nPython 3.13: do not install Boltz into this interpreter.")
        print("Cell 2 installs it into a separate 3.12 environment. ISSUE-013.")
    return 0


if __name__ == "__main__":
    # A notebook renders `raise SystemExit` as a red traceback, which makes a
    # verdict look like a crash. Pasted into a cell this prints and stops; run
    # as a script it still exits with the status.
    _status = main()
    if _status and "IPython" not in sys.modules:
        raise SystemExit(_status)
