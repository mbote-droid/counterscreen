# Kaggle cells

One file per notebook cell. **Paste the whole file** into a cell and run it —
each is plain Python with no notebook magics, so it runs unchanged in a cell,
in a terminal, and under this project's linter and type checker. The earlier
version wrapped each cell in a `CELL_n = r"""..."""` string, which made the
code uncopyable *and* invisible to `make check`; one of those cells was not
valid Python and nothing caught it (`BUILD_JOURNAL.md` ISSUE-029).

| Cell | File | Accelerator | Answers |
|---|---|---|---|
| 0 | `cell0_environment.py` | **off** | Which Python, which GPU, what is installed |
| 1 | `cell1_resolve.py` | **off** | Does Boltz resolve for this interpreter at all |
| 1b | `cell1b_nodeps_probe.py` | **off** | Optional. Whether `numpy<2.0` is a hard requirement. Not needed for the 3.12 route in cell 2 |
| 2 | `cell2_install.py` | **off** | Create a separate Python 3.12 environment with `uv` and install Boltz there, visibly, with a hard time limit |
| 3 | `cell3_metrics.py` | on | ipSAE, or PAE plus chain assignments, read from the 3.12 environment — the check that decides the project |
| 4 | `cell4_smoke_prediction.py` | **on** | One real Boltz prediction: seconds, peak GPU memory, whether the PAE file and chain order are written, and whether pTMEnergy exists. Plumbing input, not a result |
| 5 | `cell5_ptmenergy.py` | **on** | Runs Boltz through a small wrapper that also saves the PAE logits, then checks them against Boltz's own PAE and ipTM and prints pTMEnergy. DECISIONS.md D-8 |
| 6 | `cell6_noise_floor.py` | **on** | Folds one input six times (five seeds, then the first seed again): the spread of each metric, and whether a seed reproduces. Needs cell 5 run first in the same session |
| 7 | `cell7_ipsae_check.py` | either | Computes ipSAE for every saved prediction two ways, ours and the author's `ipsae.py` (downloaded; needs internet), and prints both. Needs cells 4 to 6 run first in the same session. No GPU used |
| 8 | `cell8_esmfold2_install.py` | **off** | Create a separate Python 3.12 environment (`esm-venv`) with `uv` and install `esm` (ESMFold2) there, visibly, with a hard time limit |
| 9 | `cell9_esmfold2_probe.py` | **on** | Folds the cell 4 plumbing input once with ESMFold2 in a child process and reports: load and fit on the GPU, seconds, peak memory, what the result holds (ptm, iptm, PAE matrix, per-chain-pair ipTM), and whether a seed reproduces. Independent of cells 2 to 7 |
| 10 | `cell10_esmfold2_repro.py` | **on** | ESMFold2 reproducibility: five same-seed folds, five different seeds, LM dropout off, PyTorch deterministic mode, one fold at the default 200 sampling steps, and a check that the prepared input is identical between builds. Prints the same-seed drift as a share of the seed-to-seed spread. Needs cell 8 first; about half an hour on a T4 |
| 11 | `cell11_esmfold2_orientation.py` | **on** | Tests which index of the ESMFold2 PAE matrix is the aligned residue. Folds the 7OW5 HLA platform (residues 1 to 180) plus the wild-type peptide for three seeds, computes the true aligned error from the crystal, and compares it with PAE and PAE transposed (Spearman, bootstrap over residues). The decision rule is in the file header. Also reports platform and peptide RMSD and ipSAE. Needs cell 8 first and internet for the crystal file; about ten minutes on a T4 after the model loads |
| 12 | `cell12_esmfold2_ladder.py` | **on** | ESMFold2 on real constructs of growing size from 7OW6: platform + peptide, full pMHC, platform + peptide + TCR, full pMHC + TCR. One fold each in ascending size, stopping at the first out-of-memory. Reports seconds, peak GPU memory, ptm, iptm, accuracy against the crystal (MHC, peptide and TCR placement), ipSAE in both directions and the PAE orientation test on each complex. Needs cell 8 first and internet for the crystal file; up to about an hour on a T4 |
| 13 | `cell13_esmfold2_beta2m.py` | **on** | Folds the 7OW6 platform + peptide with and without beta-2 microglobulin for three seeds, paired by seed, and compares the peptide CA RMSD against the crystal. The decision rule (a gain of at least 0.5 A in every seed) is in the file header. Also reports seconds, memory, ipSAE in both directions and the PAE orientation comparison. Needs cell 8 first and internet for the crystal file; about 20 minutes on a T4 after the model loads |
| 14 | `cell14_esmfold2_paired.py` | **on** | Folds the 7OW6 (G12D) and 7OW5 (wild-type) platform + peptide for five seeds each, ten folds, and compares each prediction with its own crystal. Reports whether the displaced peptide placement at residues 5 to 7 depends on the peptide (rule in the file header), plus a pMHC-only noise floor for ipSAE in both directions. Needs cell 8 first and internet for both crystal files; about 20 minutes on a T4 after the model loads |
| 15 | `cell15_esmfold2_free_pmhc.py` | **on** | Folds the same ten constructs as cell 14 and compares each prediction with the free pMHC crystals 7OW4 (G12D) and 7OW3 (wild type), which hold no TCR and have four copies each. Only copies that record peptide residues 5 to 7 are used (amendment A16): the G12D crystal has none, so the decision uses the five wild-type folds and the rule gives case 1, 2 or 3. Also reports the recorded residues, B-factors and occupancy of each copy, and a backbone-only comparison with the free 10-mer structures of other G12 variants. Needs cell 8 first and internet for up to nine crystal files; about 20 minutes on a T4 after the model loads |

Cells 0–2 need no GPU, and a GPU session spends the 30 h/week quota at
wall-clock rate whether or not the GPU is touched. **When the run will go on to
cell 4, switch the accelerator on before cell 0 and run every cell in one
session.** Switching it later restarts the session and the environment from
cell 2 may not survive, so the install would be repeated and nothing would be
saved. Use the accelerator-off route only for runs that stop at cell 3.

## Python 3.13 and the isolated environment

Kaggle's image runs Python 3.13. Boltz pins `numpy<2.0`, which has no 3.13
wheel, so installing Boltz into the image's interpreter tries to build numpy
and scipy from source (`BUILD_JOURNAL.md` ISSUE-013).

Cell 2 avoids this. It creates `/kaggle/working/boltz-venv` with Python 3.12
using `uv`, installs Boltz there, and leaves the image's numpy and scipy alone.
Cell 3 then inspects Boltz by running that environment's interpreter, so run
cell 2 before cell 3. Nothing needs pinning in the notebook settings.

The environment lives in `/kaggle/working`. **Changing the accelerator restarts
the session, and the environment may not survive it** (`BUILD_JOURNAL.md`
ISSUE-031). Cell 3 now says so instead of failing. Two ways to avoid it:

- Switch the accelerator on before cell 0 and run all the cells in one
  session. This costs a few minutes of GPU quota during the install.
- Or cells 0 to 2 run first, the accelerator is switched, and cell 2 runs again
  before cell 3. Cell 2 replaces an existing environment, so repeating it is
  safe.
