# GPU benchmark

**Status: partly measured.** Every compute decision in this project derives from
this file. `PROTOCOL.md` §10 is explicit that the earlier budget was wrong
because it was estimated: it assumed ~32 s per co-folding prediction where
60–120 s is realistic for a ~240-residue complex on a T4, turning an 8-hour
stage into 15–30 hours. Budgets derive from measurements, not estimates.

Each row holds the measured value and a pass or fail. A blank row is not a
pass.

The measurements come from the cells in `scripts/kaggle/`, one file per cell, pasted whole. The install and import
cells run with the **accelerator off**: neither needs a GPU, and a GPU session
spends the 30 h/week quota at wall-clock rate whether or not the GPU is
touched. `BUILD_JOURNAL.md` ISSUE-027 records why those cells stream their
output instead of piping it.

---

## Environment

Recorded because the execution environment cannot be pinned by us.
`DESIGN.md` §5: Kaggle notebooks run Kaggle's container, so the base image
digest is recorded at run time into the provenance manifest instead.

| Item | Value |
|---|---|
| GPU, memory, driver | `2 × Tesla T4, 15360 MiB each, driver 580.178.04` |
| Container image digest | `gcr.io/kaggle-gpu-images/python@sha256:de153e6d3038…eea01` |
| Python | `3.13.18` (measured 5 Nov; 3.13.16 on 3 Nov) |
| torch | `2.11.0+cpu` with the accelerator off; the CUDA build returns with it on |
| numpy | `2.1.3` — **above boltz's `numpy<2.0` pin**, so installing boltz here downgrades it to 1.26.4, which has no 3.13 wheel |
| scipy | `1.16.3` — follows numpy down for the same reason |
| CPU cores | `4` |
| Date run | `TO RECORD` |

> Jobs do not span both T4s. Budget against **one 15 GB card**.
>
> **Install Boltz into a Python 3.12 environment.** `scripts/kaggle/cell2_install.py`
> does this with `uv`, so the image's Python 3.13 is left alone. Measured on 5 Nov:
> Boltz pins `numpy<2.0`, numpy gained 3.13 wheels only at 2.1, and scipy is
> dragged below 3.13 wheel availability by the same constraint — so on 3.13
> pip builds numpy and scipy from source, which fails without a Fortran
> compiler and takes tens of minutes with one. `BUILD_JOURNAL.md` ISSUE-013
> carries the full resolve. This also removes the `requires-python` conflict
> for `counterscreen` itself.

## Install verification

A failure here is a result, not an obstacle to work around. The fallback is recorded
taken.

| Check | Pass condition | Result |
|---|---|---|
| RFdiffusion runs | one backbone produced end to end | `TO RECORD` |
| ProteinMPNN runs | sequences produced for that backbone | `TO RECORD` |
| ESMFold runs | monomer prediction produced | `TO RECORD` |
| Protenix installs and runs | complex prediction produced | `TO RECORD` |
| Boltz installs and runs | complex prediction produced | **Pass.** 2.2.1 in a Python 3.12 venv; one 179-residue prediction produced on a T4 (cell 4, 3 Dec). |
| PyRosetta installs and licenses | interface score produced, or fallback selected per §7.3 | `TO RECORD` |
| Foldseek installs, PDB database downloads | TM-score returned against a known structure | `TO RECORD` |
| `binder-prescreen` installs | `--skip-prior-art` runs clean on a test FASTA | `TO RECORD` |

**`ESMFold2` is a real release** (source at commit `0e49787`; MIT licence for code and weights). It was run on a T4; results are in the section "ESMFold2 on a T4" below.

## pTMEnergy

RH3 (amendment A14) needs it. Boltz does not emit it, so cell 5 saves the PAE logits and `counterscreen.score.ptm_energy` computes it (DECISIONS.md D-8).

| Check | Result |
|---|---|
| Logits shape (179, 179, 64) with chains in order | **Pass.** Chains: 169 tokens then 10 tokens. |
| Expected error from logits equals Boltz's PAE file | **Pass.** Worst gap 0.00001 Å. |
| ipTM recomputed from logits equals Boltz's ipTM | **Pass.** 0.6029 and 0.6029. |
| pTMEnergy value on the plumbing input | -2.4921. One value on one run; meaningful only as a margin within one model. |

RH3's remaining condition in A14 is unchanged: it runs only if error distributions are available for the pairs being scored.

## The check that decides the project

| Check | Pass condition | Result |
|---|---|---|
| Interface confidence metric available | **ipSAE emitted directly**, or **a PAE matrix plus chain assignments** so ipSAE can be computed | **Boltz: pass.** Full PAE matrix written; chain order read from the saved logits' chain ids. ipSAE is to be computed from the PAE matrix and the chain boundaries. Protenix and ESMFold not yet run. |

**If neither holds for any model in the stack, `PROTOCOL.md` §7.1 has no
input and the plan must change.** A metric that was not registered is not
substituted.

Each model's emitted outputs are listed individually, not as whether it "has confidence":

| Model | Metrics emitted | PAE matrix available | Chain assignments available |
|---|---|---|---|
| Protenix | `TO RECORD` | `TO RECORD` | `TO RECORD` |
| Boltz 2.2.1 | Measured 3 and 6 Dec on a 179-residue, two-chain input: `ptm`, `iptm`, `protein_iptm`, `chains_ptm`, `pair_chains_iptm`, `complex_plddt`, `complex_iplddt`, `complex_pde`, `complex_ipde`, `confidence_score`, plus per-residue pLDDT. **No ipSAE. No pTMEnergy.** The raw PAE logits are computed and discarded; cell 5 saves them without editing Boltz. | **Yes.** `pae_*.npz` is 179 × 179 for 179 residues (`--write_full_pae`). The saved logits are 179 × 179 × 64 and reproduce Boltz's PAE file (worst gap 0.00001 Å). | **Yes.** Tokens run in the order given: chain 0 for 169 tokens, then chain 1 for 10 tokens (cell 5, 6 Dec). |
| ESMFold | `TO RECORD` | `TO RECORD` | `TO RECORD` |

`counterscreen.fold.adapter.objective_has_an_input` applies this rule to an
adapter's declaration, so the decision is made by code against a declaration
rather than by recollection.

## ipSAE against the author's script

Cell 7, 13 Dec, run after cells 4 to 6 in a fresh session (Boltz-2 2.2.1, T4). It computed ipSAE for every saved PAE file with `counterscreen.score.ipsae` logic and with Dunbrack's `ipsae.py` (downloaded from github.com/DunbrackLab/IPSAE `main`, sha256 `10cf9b08c68c91e06cb28526cf2026f47a3980c9048fd3226d13e3304eaf1c27`, 45,140 bytes), run unchanged with PAE cutoff 10 and distance cutoff 10 on the same PAE file and PDB.

**Result: 9 of 9 predictions agree** (largest gap below 0.000001; the script prints six decimals). Both directions and the maximum match, and the direction is not swapped, so both sides read the PAE matrix in the same orientation.

| Prediction | A to B | B to A | max |
|---|---|---|---|
| seed101 (and again) | 0.1052 | 0.4464 | 0.4464 |
| seed102 | 0.0311 | 0.2392 | 0.2392 |
| seed103 | 0.0104 | 0.0108 | 0.0108 |
| seed104 | 0.1566 | 0.5671 | 0.5671 |
| seed105 | 0.0263 | 0.1994 | 0.1994 |
| timed / warmup / with_logits (unseeded) | 0.0238 / 0.0600 / 0.0265 | 0.1432 / 0.3821 / 0.1919 | same as B to A |

What this does and does not show:

- It shows our implementation reproduces the author's script on real Boltz output, for two chains, cutoff 10, and one 169-residue chain against a 10-residue chain. It does not show that the script itself is right against the paper; both follow the same definition.
- **ipSAE is very noisy across seeds on this input.** The maximum over the five seeds is 0.4464, 0.2392, 0.0108, 0.5671, 0.1994: mean 0.29, SD about 0.22. Seed 103 gives almost no interface (0.01) where seed 104 gives 0.57. This is a plumbing input (arbitrary peptide, no MSA), so the size is not the floor to register, but a margin of two ipSAE values will inherit this spread.
- **Seeds reproduced across sessions.** Cell 6 in this session gave the same numbers as in the earlier session, to four decimals, for all five seeds (for example seed 101 ipTM 0.8445, pTMEnergy -3.0850). Both sessions used a T4 and the same Boltz version. Other GPU types are not tested.
- Unseeded runs differ as before: ipTM 0.6965 (cell 4) and 0.7022 (cell 5) here, against 0.7934 and 0.6264 in the earlier session.

## Throughput

| Measurement | Seconds | Notes |
|---|---|---|
| Co-folding, truncated construct (~190 residues) | 69 to 72 wall clock (13 Dec re-run), about 24 in the prediction step | Boltz-2, one T4, no MSA, one sample; 179 residues. Peak GPU memory about 2.7 GB (sampled every 2 s). The wall clock includes model loading. Plumbing input, not the real construct. (10 Dec, old sequence: 64 and about 22.) |
| Co-folding, full complex (~390 residues) | `TO RECORD` | finalists only |
| RFdiffusion, one backbone | `TO RECORD` | |
| ESMFold, one monomer | `TO RECORD` | |

### Derived budget

`PROTOCOL.md` §10:

```
N_designs = (available_hours × 3600) / (n_targets × n_seeds × s_per_prediction)
```

At 3 targets × 2 seeds, with the measured seconds per prediction:

| Available hours | s/prediction | Designs screenable |
|---|---|---|
| `TO RECORD` | `TO RECORD` | `TO RECORD` |

Contingency ladder if over budget, in order: reduce tier-4a seeds to 2;
truncate further; cut backbone count; drop optional decoys D3–D5; drop the AF2
orthogonal check on finalists. **Never cut the control panel or the
counter-screen.**

## Noise floor

The **same input is run five times** and the spread of every confidence
metric recorded. That spread is the **campaign noise floor**: it sets G4's denominator
together with each design's own seed SD, sets the ranking tie tolerance on its
own, and is the tolerance band for CI assertions on GPU stages
(`PREREGISTRATION.md` §5, amendments A6 and A9).

| Metric | Mean | SD | n |
|---|---|---|---|
| `TO RECORD` (the registered floor, from the real control-panel constructs) | | | 5 |

**Correction, 12 Dec.** The KRAS sequence in cells 4 to 6 had been typed from memory and differed from UniProt at six residues besides the intended G12D (151, 153, 165 to 168). It is now taken from UniProt and checked by a test. Every number in the "First look, 10 Dec" block below was produced with the old sequence and is kept only as history. The re-run on 13 Dec, with the corrected sequence, follows.

**Re-run, 13 Dec, corrected sequence, plumbing input.** Cells 4, 5 and 6, Boltz-2 2.2.1, one T4 (run from a phone; the outputs were copied as text), KRAS G12D (UniProt P01116 residues 1 to 169) plus the same arbitrary 10-residue peptide, no MSA, seeds 101 to 105. Still a plumbing input, **not** the floor to register.

| Metric | Mean | SD | Min | Max | n |
|---|---|---|---|---|---|
| `iptm` | 0.7254 | 0.1535 | 0.4844 | 0.8723 | 5 |
| `ptm` | 0.9541 | 0.0144 | 0.9329 | 0.9719 | 5 |
| `complex_plddt` | 0.8758 | 0.0142 | 0.8614 | 0.8994 | 5 |
| `complex_iplddt` | 0.7703 | 0.0301 | 0.7498 | 0.8186 | 5 |
| `confidence_score` | 0.8458 | 0.0248 | 0.8164 | 0.8739 | 5 |
| `ptm_energy` | -2.7780 | 0.3859 | -3.2428 | -2.2807 | 5 |

- **A seed reproduces a result exactly, again.** Seed 101 run twice gave a gap of 0.000000 on every metric, pTMEnergy included.
- **The pattern held with the corrected sequence:** ipTM and pTMEnergy move a lot between seeds; pTM and pLDDT move little. ipTM ranged from 0.48 to 0.87 on an unchanged input.
- **The size of the spread changed with the sequence** (ipTM SD 0.11 before, 0.15 now; pTMEnergy SD 0.16 before, 0.39 now). With five seeds an SD is itself imprecise, so this does not show that the floor depends on the construct, but it is a reason not to carry a floor from one construct to another.
- **Cells 4 and 5 (unseeded):** cell 4 gave ipTM 0.7934 and cell 5 gave 0.6264 on the same input, a second example of run-to-run variation without a fixed seed. Cell 5's checks all passed: logits shape (179, 179, 64); expected PAE from the logits matches Boltz's PAE file (worst gap 0.00001 Å); ipTM from the logits equals Boltz's (0.6264); pTMEnergy -2.5537; chains in token order (0, 169 residues) then (1, 10 residues).
- **Cell 4 outputs confirmed:** `confidence_smoke_model_0.json`, `pae_smoke_model_0.npz` (key `pae`, 179 by 179), `smoke_model_0.pdb` (chain A 169, chain B 10) under `predictions/smoke/`. These are the names `counterscreen.fold.boltz` reads.
- **Time:** 69 s wall clock for the timed run, peak GPU memory about 2725 MiB; cell 6 runs took 71 to 72 s each with model loading.

**First look, 10 Dec, plumbing input.** Cell 6, Boltz-2 2.2.1, one T4, KRAS G12D plus an arbitrary 10-residue peptide, no MSA, seeds 101 to 105. This shows the method works and gives a first idea of the spread. It is **not** the floor to register, because the input and the no-MSA setting are not the real ones.

| Metric | Mean | SD | Min | Max | n |
|---|---|---|---|---|---|
| `iptm` | 0.5292 | 0.1113 | 0.3630 | 0.6731 | 5 |
| `ptm` | 0.9404 | 0.0087 | 0.9286 | 0.9527 | 5 |
| `complex_plddt` | 0.8928 | 0.0078 | 0.8823 | 0.9016 | 5 |
| `complex_iplddt` | 0.8111 | 0.0182 | 0.7850 | 0.8304 | 5 |
| `confidence_score` | 0.8201 | 0.0260 | 0.7826 | 0.8559 | 5 |
| `ptm_energy` | -2.3785 | 0.1561 | -2.6079 | -2.1700 | 5 |

- **A seed reproduces a result exactly.** Seed 101 run twice gave a gap of 0.000000 on every metric, including pTMEnergy (same machine, same Boltz version). Whether this holds across GPU types is not tested.
- **Interface metrics are far noisier than whole-complex metrics.** ipTM and pTMEnergy move a lot between seeds; pTM and pLDDT hardly move. The earlier unseeded pair (0.786 and 0.603) fits inside this spread.
- **Time:** 64 s per run on average with model loading included, about 22 s in the prediction step.

**Early warning, 6 Dec.** Two runs of the identical input (cell 4 on 3 Dec, cell 5 on 6 Dec; no seed fixed, no MSA) gave an ipTM of 0.786 and 0.603. That is one pair of runs on a plumbing input, so it is not the noise floor, but it is a large gap and a reason to fix and record seeds from now on and to measure the floor properly before any gate uses it.

**Five is a floor, not a target.** More repeats are accepted and give a better
estimate; fewer are refused.

How the recorded number is used, per amendment A9:

| Use | Quantity |
|---|---|
| G4 denominator | `max(this SD, the design's own pooled seed SD)` |
| Ranking tie tolerance | `0.5 × this SD`, alone |

It is stored as a `counterscreen.core.noise.NoiseFloor`, which requires the metric
name, the SD, the repeat count and a source pointing back at this sheet. There
are no defaults: a gate cannot run against a floor nobody measured, and an SD
of zero is refused as a failed measurement rather than taken as a perfectly
reproducible model. `DECISIONS.md` D-5 carries the argument for the maximum.

## ESMFold2 on a T4

Model `biohub/ESMFold2.1`, `esm` 3.5.1, PyTorch 2.16.0+cu132, Tesla T4 (14.6 GiB). Input: the plumbing input of cell 4 (KRAS 1 to 169 with G12D plus an arbitrary 10-residue peptide, 179 residues, no MSA), 20 loops, 100 sampling steps unless stated. The peptide is arbitrary, so the scores below say nothing about binding.

**Fit and speed** (cell 9). The model loads and folds on the T4. Load 276 s including a download of about 2 min. Peak GPU memory during a fold 7.29 GiB. A fold takes about 75 s (73 to 75 s in steady state). One fold at 200 sampling steps (the default) took 78 s against 75 s at 100 steps, so the sampling steps are a small part of the time. For comparison, Boltz took 64 to 72 s wall clock on the same input.

**What the result holds.** `ptm`, `iptm`, a per-token `pae` (179 x 179, 0.25 to 30.25 A, mean |PAE - PAE.T| 3.2 A), `pair_chains_iptm`, `residue_index`, `entity_id`, `plddt`. It holds no PAE logits, so a pTMEnergy for ESMFold2 needs a wrapper like the one in cell 5. The PAE orientation is covered in the next paragraph.

**PAE orientation** (read from sources, then confirmed against the 7OW5 crystal structure with cell 11). Convention used throughout: `PAE[i, j]` is the expected position error of residue `j` when the structures are aligned on residue `i` (rows are the aligned residue, columns the scored residue).
- AlphaFold documentation defines PAE as the error at residue X when aligned on residue Y (EMBL-EBI AlphaFold course; AlphaFold Database FAQ). A PAE viewer that documents the AlphaFold 3 file format states `pae[y][x]` is the error at scored residue x for aligned residue y.
- The author's `ipsae.py` (SHA-256 `10cf9b08c68c91e06cb28526cf2026f47a3980c9048fd3226d13e3304eaf1c27`, 45,140 bytes; same file cell 7 downloads) takes, for a residue `i` of the first chain, the row `pae_matrix[i]` over residues of the second chain (lines 759 and 799), and labels the first chain "AlignChn" and the second "ScoredChn" (line 770). Our `ipsae_directional(pae, asym_id, from_chain, to_chain)` uses the same indexing, and agrees with that script on all 9 Boltz predictions (cell 7), so the Boltz matrix follows this convention.
- ESMFold2 source (commit `0e49787`, `esm/models/esmfold2/model.py`, `_pair_scores`): `ptm_per_row[i]` is the mean over columns `j` of the per-pair TM term computed from row `i` of the PAE logits, and pTM is the maximum over rows; `iptm_per_row` is the same over columns in other chains; a comment states `chain_tm[c1][:, i]` is the mean over columns `j` in chain `c1`. That is the AlphaFold definition with rows as the aligned residue. No transpose is applied to `pae` between the head and the returned result (`processor.py` passes it through).
- Check against a crystal structure (cell 11, T4, deterministic mode). Construct: HLA-A*11:01 platform from 7OW5 chain A (179 observed residues of 1 to 180; residue 1 is not observed) plus the wild-type peptide `VVVGAGGVGK` (chain C), 189 residues. For each residue `i` the prediction was fitted to the crystal on the backbone frame of `i` (N, CA, C), and the CA error at every residue `j` gives the true aligned error `E[i, j]`. Spearman correlation with `E` over all off-diagonal pairs, with a bootstrap over residues (1000 draws, 95% interval), was compared for PAE and PAE transposed. The rule was fixed before the run: rows are aligned if the difference is at least 0.05 and its interval is above 0.
- Result: all three seeds meet the rule.

| Seed | rho, PAE | rho, PAE transposed | Difference (95% interval) | Mean abs gap to E, PAE | Mean abs gap to E, PAE transposed |
|---|---|---|---|---|---|
| 101 | 0.667 | 0.549 | +0.118 (0.072 to 0.164) | 1.24 A | 1.77 A |
| 102 | 0.665 | 0.544 | +0.121 (0.077 to 0.165) | 1.20 A | 1.72 A |
| 103 | 0.675 | 0.543 | +0.132 (0.083 to 0.177) | 1.25 A | 1.83 A |

- Reading: rows are the aligned residue, as the three sources state. The effect is moderate, because most of the PAE matrix is close to symmetric and both orientations correlate with `E`.
- Limits: one complex, one crystal structure, one GPU type. The three seeds fold the same input, so they are not independent tests. The bootstrap treats residues as independent, which they are not, so the intervals are narrower than they should be. The margin over the 0.05 threshold is about 0.02 to 0.03 at the lower end of each interval.
- Accuracy against the crystal on this construct: platform CA RMSD 0.38 to 0.41 A; peptide CA RMSD 1.87 to 2.16 A after fitting on the platform.
- ipSAE on this real complex (cutoff 10 A): platform to peptide 0.485 to 0.493, peptide to platform 0.921 to 0.925; 2985 to 3007 interface entries are under the cutoff. The two directions differ by about a factor of two, so the direction used must be stated with every ipSAE value. The three-seed spread is small (0.008 and 0.004).
- Only the printed output of cell 11 is recorded here; the summary file and arrays were not reviewed.
- A recomputation of iptm from the saved (averaged) PAE with rows aligned gave 0.077 and 0.094 with columns aligned, against the reported 0.1395 (pair values 0.069 and 0.1395). The averaged PAE loses the distribution over bins, so this does not distinguish the two orientations.

**Reproducibility** (cell 10, two sessions). `fold()` applies dropout to the language-model embeddings at inference by default (`lm_dropout=0.3`, seeded). Mean pairwise |dPAE| over the whole matrix, in angstroms:

| Arm | Folds | Mean pairwise gap | Largest single entry | iptm SD |
|---|---|---|---|---|
| A: same seed 101, default settings | 5 | 0.067 | 1.3 to 2.7 | 0.0021 |
| B: seeds 102 to 106, default settings | 5 | 0.399 | 5.5 to 11.5 | 0.0145 |
| C: same seed, `lm_dropout=0` | 3 | 0.023 | 0.8 to 1.3 | 0.00056 |
| E: seeds 102 to 104, `lm_dropout=0` | 3 | 0.333 | 7.2 | 0.0023 |
| D: same seed, `torch.use_deterministic_algorithms(True)` | 3 | **0.000** | 0.000 | 0.000 |

- With the default settings, same-seed drift is 17% of the seed-to-seed spread in mean |dPAE| (0.067 against 0.399). With dropout off it is 7% (0.023 against 0.333).
- Deterministic mode gave identical PAE, ptm and iptm in all three folds, and PyTorch reported no operation without a deterministic implementation. It cost 78 s per fold against 75 s. The cause of the drift is therefore non-deterministic GPU kernels.
- The prepared input tensors (29) were identical between two builds, so input preparation does not contribute.
- The first fold was not slower than later folds (73.3 s against 73.1 s in one session).
- Same-seed drift sits mostly at the interface. In arm A the mean |dPAE| was 0.03 to 0.06 A within KRAS and 0.26 to 0.53 A for KRAS rows against peptide columns. Seed spread is also largest there (1.2 A in one pair).
- Turning dropout off lowered the seed spread of iptm from 0.0145 to 0.0023, but that arm has three folds, and the mean PAE seed spread changed little (0.399 to 0.333).
- Every interface PAE entry was above 13.5 A (mean 21 to 22 A), so ipSAE at the 10 A cutoff was 0.000 for all 20 folds. No entry crossed the cutoff in the five same-seed folds. The effect of drift on ipSAE for a confidently placed interface is not measured and needs a real complex.
- ESMFold2's iptm seed SD of 0.0145 on this input is about a tenth of Boltz's (0.15). This is one input with 5 seeds.

Limits: one stand-in input, one GPU type, small fold counts, no real binder.

## ESMFold2 on real constructs of growing size (cell 12)

One fold per construct on a T4 (Tesla T4, 14.56 GiB), seed 101, 20 loops, 100 sampling steps, PyTorch deterministic mode. All constructs come from the 7OW6 crystal structure (observed residues only). Peptide `VVVGADGVGK`. Only the printed output of the run is recorded here.

| Rung | Construct | Residues | Seconds | Peak GPU memory | ptm | iptm |
|---|---|---|---|---|---|---|
| R1 | platform (A 1 to 180) + peptide | 190 | 86 | 7.5 GiB | 0.971 | 0.940 |
| R2 | full pMHC (A, B, C) | 385 | 386 | 8.9 GiB | 0.968 | 0.969 |
| R3 | platform + peptide + TCR (D, E) | 616 | 1094 | 12.1 GiB | 0.909 | 0.915 |
| R4 | full pMHC + TCR | 811 | out of memory | above 14.56 GiB | | |

R4 failed while allocating 644 MiB with 13.12 GiB already allocated by PyTorch.

**Time.** Seconds grow with residues to the power 2.1 (R1 to R2) and 2.2 (R2 to R3). One fold of R3 takes 18 minutes. Three seeds of one R3 construct take about 55 minutes, and a target and a decoy about 110 minutes.

**Accuracy against the crystal** (CA RMSD of a group after fitting on HLA chain A):

| Rung | MHC | Peptide | TCR |
|---|---|---|---|
| R1 | 0.39 A | 1.83 A | |
| R2 | 0.73 A | 0.36 A | |
| R3 | 0.33 A | 0.26 A | 2.4 A |

- In these single folds the peptide was placed within 0.4 A with beta-2 microglobulin in the construct (R2, R3) and within 1.8 A without it (R1). The 7OW5 platform construct in cell 11 gave 1.9 to 2.2 A. The `SETUP.md` section 2.5 screening construct drops beta-2 microglobulin. Cell 13 repeated the comparison with three seeds; the result is in the next section and does not support a consistent gain.
- The TCR is placed within 2.4 A without an MSA. 14 TCR residues of chain D are unobserved and were folded as a continuous chain; only observed residues are scored.
- Whether 7OW6 is in the training data of ESMFold2 is not recorded (see the next section). These accuracies may be optimistic for that reason.

**ipSAE (cutoff 10 A), both directions:**

| Rung | MHC to peptide | Peptide to MHC | TCR to pMHC | pMHC to TCR |
|---|---|---|---|---|
| R1 | 0.525 | 0.941 | | |
| R2 | 0.565 | 0.859 | | |
| R3 | 0.573 | 0.841 | 0.856 | 0.749 |

The two directions of one chain pair differ by 1.1 to 1.8 times. The cause is not tested here. The direction used must be fixed before any hypothesis is run, and every value must state it.

**PAE orientation, second check.** On these three complexes the correlation with the true aligned error is higher for PAE than for PAE transposed (difference +0.166, +0.162, +0.164; rho 0.69 to 0.73 against 0.53 to 0.57; no bootstrap). This agrees with cell 11. The complexes are from one family and one seed, so this is a replication in kind, not an independent test.

Limits: one fold per rung, one seed, one GPU type, one crystal structure family.

## Beta-2 microglobulin and the peptide (cell 13)

Constructs from the 7OW6 crystal structure, folded on a T4 (Tesla T4) with seeds 101, 102 and 103, 20 loops, 100 sampling steps, PyTorch deterministic mode. R1 is the platform (chain A, residues 1 to 180) + peptide, 190 residues. R5 adds beta-2 microglobulin (chain B), 289 residues. The rule was fixed before the run: beta-2 microglobulin matters if the peptide CA RMSD of R1 exceeds that of R5 by at least 0.5 A in every seed. Only the printed output of the run is recorded here.

| Seed | Peptide CA RMSD, R1 | Peptide CA RMSD, R5 | Gain | ipSAE peptide to MHC, R1 / R5 | ipSAE MHC to peptide, R1 / R5 |
|---|---|---|---|---|---|
| 101 | 1.83 A | 1.61 A | +0.22 A | 0.941 / 0.932 | 0.525 / 0.594 |
| 102 | 1.74 A | 0.38 A | +1.36 A | 0.941 / 0.923 | 0.527 / 0.641 |
| 103 | 1.68 A | 1.57 A | +0.11 A | 0.940 / 0.932 | 0.532 / 0.589 |

Call: unresolved. One seed passes the rule; two do not.

- R1 is stable and biased. The peptide RMSD is 1.68 to 1.83 A in all three seeds here, and 1.9 to 2.2 A for the 7OW5 platform construct in cell 11.
- R5 is bimodal. One fold places the peptide within 0.4 A (seed 102) and two place it at about 1.6 A. With cell 12, five folds that contain beta-2 microglobulin give 0.26, 0.36, 0.38, 1.57 and 1.61 A. Those five are three constructs, so they are not repeats of one condition.
- The model's confidence does not tell the two modes apart. ptm and iptm are 0.969 and 0.966 in all three R5 folds. ipSAE peptide to MHC is lowest (0.923) for the fold with the best peptide placement. ipSAE MHC to peptide is highest (0.641) for that fold. Three folds are too few to conclude anything about either direction.
- Cost: R5 takes 211 s and 8.0 GiB, against 86 s and 7.5 GiB for R1.
- The platform MHC CA RMSD is 0.35 to 0.39 A for R1 and 0.48 to 0.66 A for R5.
- PAE orientation (no bootstrap): the difference in rho between PAE and PAE transposed is +0.16 to +0.17 for R1 and +0.15 to +0.17 for R5. This agrees with cells 11 and 12.
- Per-residue CA deviation of the peptide (A, after fitting on chain A), residues 1 to 10 of `VVVGADGVGK`:

| Fold | 1 | 2 | 3 | 4 | 5 | 6 (D) | 7 | 8 | 9 | 10 |
|---|---|---|---|---|---|---|---|---|---|---|
| R1 seed 101 | 0.4 | 0.1 | 0.3 | 1.0 | 1.5 | 4.0 | 3.5 | 1.2 | 0.9 | 0.2 |
| R1 seed 102 | 0.4 | 0.1 | 0.3 | 0.9 | 1.7 | 4.2 | 2.7 | 0.9 | 0.9 | 0.3 |
| R1 seed 103 | 0.4 | 0.1 | 0.3 | 0.9 | 1.8 | 3.9 | 2.7 | 0.8 | 1.0 | 0.3 |
| R5 seed 101 | 0.3 | 0.1 | 0.3 | 1.0 | 1.9 | 3.5 | 2.7 | 1.0 | 0.8 | 0.3 |
| R5 seed 102 | 0.2 | 0.1 | 0.2 | 0.3 | 0.3 | 0.4 | 0.4 | 0.3 | 0.8 | 0.3 |
| R5 seed 103 | 0.2 | 0.1 | 0.2 | 0.8 | 1.7 | 3.5 | 2.6 | 0.9 | 0.9 | 0.3 |

- The two ends of the peptide are placed within 0.4 A in every fold. The poor placements differ from the crystal in the middle, at residues 5 to 7, by 1.5 to 4.2 A, with the largest deviation at residue 6. Residue 6 is the aspartate of the G12D mutation. This is a local displacement of the central segment, not a register shift or a flipped end.
- The same pattern appears in all three R1 folds and in two of three R5 folds. The model therefore has two outcomes for this segment: one close to the crystal (R5 seed 102) and one displaced.
- The crystal is a TCR-bound structure. Whether the displaced outcome is an error or a different conformation of the free pMHC is not tested here.
- Cell 13 was run twice in separate sessions. Every RMSD, ptm, iptm, ipSAE and rho value was identical; seconds differed (R1 80 to 86 s, R5 195 and 211 s).

Limits: one crystal structure, three seeds, one GPU type. Training-data overlap of 7OW6 is not recorded.

## Target and decoy peptide on the platform (cell 14)

ESMFold2 folded the 7OW6 (G12D) and 7OW5 (wild-type) platform plus peptide for seeds 101 to 105, ten folds. Each prediction was compared with its own crystal. Each fold took about 87 s and 7.5 GiB. Constructs have 190 (G12D) and 189 (wild-type) residues.

Rule fixed before the run: the displaced placement of residues 5 to 7 depends on the peptide if the displaced fractions differ by at least 0.6, does not depend if they differ by at most 0.2, otherwise unresolved. A fold is displaced if any of residues 5 to 7 is more than 2.0 A from the crystal.

| Peptide | Displaced folds | Peptide CA RMSD (A), per seed | Residue 6 deviation (A), per seed |
|---|---|---|---|
| G12D | 4 of 5 | 1.83, 1.74, 1.68, 1.59, 0.31 | 3.95, 4.17, 3.89, 3.81, 0.26 |
| Wild type | 5 of 5 | 2.13, 1.87, 2.16, 2.12, 1.99 | 3.88, 3.53, 3.83, 3.89, 4.12 |

Result: does not depend. The fractions differ by 0.2, which is exactly the limit of the rule. Platform CA RMSD was 0.33 to 0.43 A in every fold.

Noise floor for ipSAE on this construct (mean and SD over five seeds; paired difference is G12D minus wild type for the same seed):

| Direction | G12D | Wild type | Paired difference |
|---|---|---|---|
| MHC to peptide | 0.535 +/- 0.011 | 0.490 +/- 0.005 | +0.045 +/- 0.013 |
| Peptide to MHC | 0.939 +/- 0.004 | 0.922 +/- 0.002 | +0.016 +/- 0.003 |

The sign of the difference is positive in all five seeds in both directions. The PAE orientation test (rows aligned) held in all ten folds, with differences of +0.12 to +0.16.

Findings:

- On the platform-only construct, ESMFold2 places residues 5 to 7 in the same displaced position for both peptides (1.5 to 4.2 A, largest at residue 6). Residue 6 is the residue that differs between target and decoy.
- The one crystal-like fold (G12D, seed 105) has the highest ipSAE (0.554) and iptm (0.952) of the G12D folds. This is one fold.

Limits:

- Five seeds per peptide. The displaced fraction moves in steps of 0.2, and the call sits at the edge of the rule.
- The SD is spread across seeds. It does not include systematic model error.
- The two constructs differ in length by one residue, so the ipSAE difference is not caused by the peptide change alone. The cause of the length difference was not examined.
- Both crystals may be TCR-bound. If so, a displaced peptide may be a different free-pMHC conformation, not an error. This was not tested.
- This is a pMHC-only noise floor. It is not the project margin.

## TCR-bound against free crystals (cell 15 data audit)

The audit runs before any fold. It compares each construct crystal (7OW6 G12D, 7OW5 wild type) with the free pMHC crystals (7OW4, 7OW3; four copies each) after fitting on the HLA platform. Platform CA RMSD was 0.31 A (7OW6 to 7OW4) and 0.41 A (7OW5 to 7OW3), the same by two calculations. All free copies match the construct by 100% of platform letters with no numbering shift. Biopython was not installed, so that third check was skipped.

CA deviation per peptide residue (A), TCR-bound crystal against each free copy; `-` is not recorded in the free crystal:

| Free copy | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 |
|---|---|---|---|---|---|---|---|---|---|---|
| 7OW4 A | 0.2 | 0.1 | 0.2 | 1.4 | - | - | 3.1 | 1.6 | 0.9 | 0.4 |
| 7OW4 D | 0.3 | 0.1 | 0.1 | 1.2 | - | - | 2.9 | 1.6 | 1.0 | 0.4 |
| 7OW4 G | 0.2 | 0.2 | 0.2 | 0.5 | - | - | 3.7 | 1.4 | 1.2 | 0.4 |
| 7OW4 J | 0.2 | 0.1 | 0.2 | 0.7 | - | - | 3.3 | 1.5 | 1.2 | 0.4 |
| 7OW3 A | 0.2 | 0.1 | 0.2 | 1.1 | 3.0 | 3.9 | 3.8 | 2.1 | 0.8 | 0.3 |
| 7OW3 D | 0.2 | 0.2 | 0.5 | 0.7 | - | - | - | 1.8 | 0.5 | 0.1 |
| 7OW3 G | 0.2 | 0.2 | 0.4 | - | - | - | - | 2.0 | 0.3 | 0.2 |
| 7OW3 J | 0.2 | 0.2 | 0.4 | 1.1 | 1.4 | 3.5 | 4.1 | 1.8 | 0.4 | 0.1 |

Findings:

- The anchor residues (1 to 3, 9 to 10) agree within 1.2 A in every copy, and mostly within 0.5 A. The deviation grows toward the middle of the peptide: up to 1.4 A at residue 4, up to 2.1 A at residue 8, and 3.0 to 4.1 A at residues 5 to 7 where recorded.
- The TCR-bound and free crystals therefore differ in the middle of the peptide by about as much as the cell 14 predictions differ from the TCR-bound crystals. This is one comparison of crystal against crystal. It does not decide the construct question, which stays with the wild-type folds under amendment A16.

Change to the audit made after seeing these numbers: the first version of the control judged all residues outside 5 to 7 against a limit of 2.0 A and stopped on two copies (2.11 and 2.01 A at residue 8). Residues 4 and 8 border the variable middle. The control now judges the anchor residues only, with the same limit of 2.0 A, and prints all residues. The first version was not registered; this change was made after the data were seen.

## Predictions against free pMHC crystals (cell 15)

ESMFold2 folded the cell 14 constructs (seeds 101 to 105, both peptides). Each prediction was compared with the free pMHC crystals 7OW4 (G12D) and 7OW3 (wild type), which hold no TCR and have four copies each. The data audit passed first (see the section above). Each fold took 82 to 84 s and 7.5 GiB. The ptm and iptm values equal the cell 14 values.

Rule (amendments A15 and A16), fixed before the run. A copy is usable only if CA atoms of peptide residues 5, 6 and 7 are all recorded. 7OW4 has no usable copy (residues 5 and 6 have no coordinates in any copy), so the G12D arm is not testable and is not counted. The decision uses the five wild-type folds: at most 1 displaced is case 1, at least 4 is case 2, otherwise case 3. A wild-type fold is displaced if residues 5 to 7 are more than 2.0 A from the closest usable copy. The result is case 3 if fewer than two usable copies exist, the spread between usable copies is above 2.0 A, or a fold did not finish.

Result: **case 1**. 0 of 5 wild-type folds are displaced. The platform-only construct is kept.

| Wild-type seed | Closest usable copy | Largest deviation, residues 5 to 7 (A) | Same, other usable copy (A) |
|---|---|---|---|
| 101 | J | 1.65 | 2.34 |
| 102 | A | 0.88 | 1.28 |
| 103 | A | 1.25 | 1.90 |
| 104 | A | 0.94 | 1.94 |
| 105 | J | 1.60 | 2.21 |

Two usable wild-type copies exist (chains A and J of 7OW3). The spread between them at residues 5 to 7 is 1.94 A, below the limit of 2.0 A. Peptide CA RMSD to the closest copy was 0.44 to 0.89 A. In cell 14 the same five folds were all displaced from the TCR-bound crystal 7OW5.

Not part of the rule:

- G12D folds: residues 5 and 6 have no coordinates in 7OW4. Residue 7 is recorded: the folds sit 3.70, 3.73, 3.64, 3.64 and 2.84 A from the closest 7OW4 copy (seeds 101 to 105). The wild-type folds sit 0.20, 0.65, 0.28, 0.34 and 0.57 A from 7OW3 at residue 7. This is one residue and one crystal.
- B-factors (A^2): the peptide is 24 to 53 in the four 7OW4 copies and 34 to 59 in the two usable 7OW3 copies, against platform means of 24 to 33 and 32 to 36. In the usable 7OW3 copies residues 5 to 7 are 46 to 59. B-factors are a hint of mobility only, not evidence of it.
- Other free 10-mer structures (backbone only, closest copy, report only): 9WVE (G12A) and 9WVF (G12S) were compared. Against 9WVE, 5 of 5 wild-type and 5 of 5 G12D folds were displaced. Against 9WVF, 5 of 5 wild-type and 3 of 5 G12D folds were displaced. The largest deviation from the closest copy was 1.8 to 4.1 A. 8K4T, 8K4V and 8K50 could not be compared in this run: their HLA chain is numbered from 25 and 7OW3, 7OW4, 7OW5, 7OW6 and 9WVE number it from 1. The pairing was changed to follow the sequence.

Limits:

- The call is close to the edge of the rule on two quantities. The copy spread is 1.94 A against a limit of 2.0 A. Judged against the other usable copy instead of the closest, 2 of 5 wild-type folds are displaced, which would be case 3. The rule says closest copy and that was applied.
- Only two usable wild-type copies, in one crystal form. The same wild-type folds that sit within 2.0 A of 7OW3 are 2.1 to 3.0 A from 9WVE and 2.4 to 3.0 A from 9WVF (closest copy, backbone only, different peptides), so the free-state reference is not one shape.
- The G12D arm is not tested. The residue 7 difference above is not counted.
- Agreement with 7OW3 could reflect training-data overlap. This is not recorded for ESMFold2.
- Five seeds. Seeds measure model noise and are not independent samples of a population.

## Training-data contamination

`PROTOCOL.md` §5.2 rule 3: 7OW3–7OW6 are from Poole et al. 2022. Past
AlphaFold2's 2018 cutoff but plausibly inside more recent models' training
sets. A structure that is in-distribution for a model makes that model's
control result optimistically biased, and it must be reported as such.

| Model | Stated training cutoff | 7OW structures in-distribution? |
|---|---|---|
| Protenix | `TO RECORD` | `TO RECORD` |
| Boltz | `TO RECORD` | `TO RECORD` |
| ESMFold | `TO RECORD` | `TO RECORD` |

## Report back

- Which tools installed, which failed, which fallbacks were selected
- Whether a usable interface-confidence metric exists
- Measured seconds per prediction and the derived design budget
- Noise floor per metric
- Training-cutoff findings

Anything that failed is recorded in `FINDINGS.md`, not worked around silently.
