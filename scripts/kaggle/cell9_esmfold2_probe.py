"""Cell 9 -- fold one complex with ESMFold2 and report what it emits.

`SETUP.md` section 5 asks whether a model gives an interface confidence metric:
a PAE matrix with chain assignments, so ipSAE can be computed. ESMFold2's source
shows a per-token PAE and a per-chain-pair ipTM on its result object. This cell
runs it once and reports what is true:

1. Does the model load and fit on this GPU, and how much memory it uses.
2. Does one fold finish, and how long it takes.
3. What the result holds: ptm, iptm, the PAE matrix (shape, range, asymmetry),
   per-chain-pair ipTM, residue and entity indices.
4. Does the same seed reproduce the same PAE.

The fold runs in a child process using the `esm-venv` environment from cell 8,
so a crash or an out-of-memory error cannot take the notebook down. The child
writes `esm_probe.json` and, if the fold finishes, `esm_probe_pae.npz` and
`esm_probe.cif` in `/kaggle/working/esmfold2`.

The input is the same plumbing input as cell 4 (KRAS 1-169 with G12D plus an
arbitrary 10-residue peptide). Its result is not a finding. No MSA is given.
Accelerator **on**, in the same session as cell 8.

What this cell cannot show: the PAE orientation (which index is the aligned
residue). The matrix alone does not reveal it; the model's source and a
comparison against a known structure do.
"""

import json
import subprocess
import sys
from pathlib import Path
from typing import Any

NO_ENVIRONMENT = 4
NO_GPU = 5
PROBE_FAILED = 6
NO_PAE = 7
MODEL_ID = "biohub/ESMFold2.1"
SEED = 101
TIMEOUT_SECONDS = 3600

KRAS_G12D = (
    "MTEYKLVVVGADGVGKSALTIQLIQNHFVDEYDPTIEDSYRKQVVIDGETCLLDILDTAGQEEYSAMRDQYMRTGEGFLC"
    "VFAINNTKSFEDIHHYREQIKRVKDSEDVPMVLVGNKCDLPSRTVDTKQAQDLARSYGIPFIETSAKTRQRVEDAFYTLV"
    "REIRQYRLK"
)
PEPTIDE = "GADGVGKSAL"  # arbitrary; plumbing only

_WORKING = Path("/kaggle/working")
_BASE = _WORKING if _WORKING.is_dir() else Path.cwd()
VENV_PYTHON = _BASE / "esm-venv" / "bin" / "python"
WORK = _BASE / "esmfold2"
SCRIPT = WORK / "probe_run.py"
SUMMARY = WORK / "esm_probe.json"

PROBE_SCRIPT = """
import json
import sys
import time
import traceback
from pathlib import Path
from typing import Any

import numpy as np

work = Path(sys.argv[1])
model_id = sys.argv[2]
seq_a = sys.argv[3]
seq_b = sys.argv[4]
seed = int(sys.argv[5])
out = {"model_id": model_id, "stages": {}}


def save() -> None:
    (work / "esm_probe.json").write_text(json.dumps(out, indent=2))


def stage(name, fn):
    start = time.monotonic()
    try:
        value = fn()
    except Exception as exc:  # report, do not hide
        out["stages"][name] = {
            "ok": False,
            "error": f"{type(exc).__name__}: {exc}",
            "trace": traceback.format_exc()[-1500:],
        }
        save()
        return None
    out["stages"][name] = {"ok": True, "seconds": round(time.monotonic() - start, 1)}
    save()
    return value


import torch

out["torch"] = torch.__version__
out["cuda"] = bool(torch.cuda.is_available())
if out["cuda"]:
    props = torch.cuda.get_device_properties(0)
    out["gpu"] = props.name
    out["gpu_memory_gib"] = round(props.total_memory / 2**30, 1)
    out["bf16_supported"] = bool(torch.cuda.is_bf16_supported())
save()

from esm.models.esmfold2 import (
    ESMFold2InputBuilder,
    EsmFold2Model,
    ProteinInput,
    StructurePredictionInput,
)

model = stage("load", lambda: EsmFold2Model.from_pretrained(model_id, device="cuda").eval())
if model is None:
    sys.exit(0)
out["peak_gib_after_load"] = round(torch.cuda.max_memory_allocated() / 2**30, 2)

spi = StructurePredictionInput(
    sequences=[ProteinInput(id="A", sequence=seq_a), ProteinInput(id="B", sequence=seq_b)]
)


def fold():
    return ESMFold2InputBuilder().fold(
        model, spi, num_loops=20, num_sampling_steps=100, num_diffusion_samples=1, seed=seed
    )


torch.cuda.reset_peak_memory_stats()
first = stage("fold", fold)
out["peak_gib_fold"] = round(torch.cuda.max_memory_allocated() / 2**30, 2)
save()
if first is None:
    sys.exit(0)

pae = None if first.pae is None else first.pae.float().numpy()
info = {
    "ptm": first.ptm,
    "iptm": first.iptm,
    "has_pae": pae is not None,
    "has_pair_chains_iptm": first.pair_chains_iptm is not None,
    "has_pae_logits": hasattr(first, "pae_logits"),
}
for name in ("residue_index", "entity_id", "plddt"):
    value = getattr(first, name, None)
    info[name + "_shape"] = None if value is None else list(value.shape)
if first.pair_chains_iptm is not None:
    info["pair_chains_iptm"] = first.pair_chains_iptm.float().tolist()
if pae is not None:
    info["pae_shape"] = list(pae.shape)
    info["pae_min"] = float(pae.min())
    info["pae_max"] = float(pae.max())
    info["pae_asymmetry_mean_abs"] = float(np.abs(pae - pae.T).mean())
    np.savez(work / "esm_probe_pae.npz", pae=pae, n_a=len(seq_a), n_b=len(seq_b))
out["result"] = info
(work / "esm_probe.cif").write_text(first.complex.to_mmcif())
save()

second = stage("fold_repeat", fold)
if second is not None and pae is not None and second.pae is not None:
    out["repeat_max_abs_pae_gap"] = float(np.abs(second.pae.float().numpy() - pae).max())
save()
"""


def verdict(summary: dict[str, Any]) -> tuple[int, list[str]]:
    """Turn the child's summary into a status and plain lines."""
    lines: list[str] = []
    stages = summary.get("stages", {})
    gpu = summary.get("gpu", "none")
    lines.append(
        f"GPU: {gpu}, {summary.get('gpu_memory_gib', '?')} GiB; torch {summary.get('torch')}"
    )
    for name in ("load", "fold", "fold_repeat"):
        stage = stages.get(name)
        if stage is None:
            lines.append(f"{name}: not reached")
        elif stage["ok"]:
            lines.append(f"{name}: ok in {stage['seconds']} s")
        else:
            lines.append(f"{name}: FAILED {stage['error']}")
    if "peak_gib_fold" in summary:
        lines.append(f"peak GPU memory during fold: {summary['peak_gib_fold']} GiB")
    if not stages.get("load", {}).get("ok") or not stages.get("fold", {}).get("ok"):
        lines.append("No prediction was produced, so what ESMFold2 emits is still unrecorded.")
        return PROBE_FAILED, lines
    result = summary["result"]
    lines.append(f"ptm {result['ptm']}, iptm {result['iptm']}")
    if not result["has_pae"]:
        lines.append("The result holds no PAE matrix: ipSAE cannot be computed from it.")
        return NO_PAE, lines
    lines.append(
        f"PAE {result['pae_shape']}, range {result['pae_min']:.2f} to {result['pae_max']:.2f} A, "
        f"mean |PAE - PAE.T| {result['pae_asymmetry_mean_abs']:.3f}"
    )
    lines.append(
        f"per-chain-pair ipTM: {result.get('pair_chains_iptm')}; "
        f"residue_index {result['residue_index_shape']}, entity_id {result['entity_id_shape']}"
    )
    lines.append(f"PAE logits on the result object: {result['has_pae_logits']}")
    if "repeat_max_abs_pae_gap" in summary:
        lines.append(
            f"same seed, second fold: largest PAE gap {summary['repeat_max_abs_pae_gap']:.6f} A"
        )
    lines.append(
        "PAE orientation (which index is the aligned residue) is not shown by this output."
    )
    return 0, lines


def main() -> int:
    """Run the fold in the esm environment and print what it produced."""
    if not VENV_PYTHON.exists():
        print(f"No esm environment at {VENV_PYTHON}. Cell 8 creates it.")
        return NO_ENVIRONMENT
    WORK.mkdir(parents=True, exist_ok=True)
    SUMMARY.unlink(missing_ok=True)
    SCRIPT.write_text(PROBE_SCRIPT, encoding="utf-8")
    command = [str(VENV_PYTHON), str(SCRIPT), str(WORK), MODEL_ID, KRAS_G12D, PEPTIDE, str(SEED)]
    try:
        proc = subprocess.run(command, text=True, timeout=TIMEOUT_SECONDS, check=False)
    except subprocess.TimeoutExpired:
        print(f"The fold ran past {TIMEOUT_SECONDS} s and was stopped.")
        return PROBE_FAILED
    if not SUMMARY.exists():
        print(f"The probe wrote no summary (exit {proc.returncode}); its output is above.")
        return PROBE_FAILED
    summary = json.loads(SUMMARY.read_text(encoding="utf-8"))
    if not summary.get("cuda"):
        print("No GPU is visible to PyTorch in the esm environment.")
        return NO_GPU
    status, lines = verdict(summary)
    print("\n".join(lines))
    print(f"Summary: {SUMMARY}")
    return status


if __name__ == "__main__":
    _status = main()
    if _status and "IPython" not in sys.modules:
        raise SystemExit(_status)
