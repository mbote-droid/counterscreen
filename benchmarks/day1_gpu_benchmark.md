# Day-1 GPU benchmark

**Status: not yet run.** Every compute decision in this project derives from
this file. `PROTOCOL.md` §10 is explicit that the earlier budget was wrong
because it was estimated: it assumed ~32 s per co-folding prediction where
60–120 s is realistic for a ~240-residue complex on a T4, turning an 8-hour
stage into 15–30 hours. **Do not plan from estimates.**

Fill each row with the measured value and a pass or fail. A blank row is not a
pass.

**Run the cells in `scripts/kaggle/`**, one file per cell, pasted whole, and run the install and import
cells with the **accelerator off**: neither needs a GPU, and a GPU session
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

A failure here is a result, not an obstacle to work around. Record the fallback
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

**`ESMFold2` may not exist as a distinct release.** The name entered this
specification from a secondary source and was never verified. Check whether it
is a real separate package; if not, use ESMFold and amend `PROTOCOL.md` §6.
Record which is the case: `TO RECORD`.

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
input and the plan must change before Day 2.** Stop and report rather than
substituting a metric that was not registered.

Record exactly what each model emits, not whether it "has confidence":

| Model | Metrics emitted | PAE matrix available | Chain assignments available |
|---|---|---|---|
| Protenix | `TO RECORD` | `TO RECORD` | `TO RECORD` |
| Boltz 2.2.1 | Measured 3 and 6 Dec on a 179-residue, two-chain input: `ptm`, `iptm`, `protein_iptm`, `chains_ptm`, `pair_chains_iptm`, `complex_plddt`, `complex_iplddt`, `complex_pde`, `complex_ipde`, `confidence_score`, plus per-residue pLDDT. **No ipSAE. No pTMEnergy.** The raw PAE logits are computed and discarded; cell 5 saves them without editing Boltz. | **Yes.** `pae_*.npz` is 179 × 179 for 179 residues (`--write_full_pae`). The saved logits are 179 × 179 × 64 and reproduce Boltz's PAE file (worst gap 0.00001 Å). | **Yes.** Tokens run in the order given: chain 0 for 169 tokens, then chain 1 for 10 tokens (cell 5, 6 Dec). |
| ESMFold | `TO RECORD` | `TO RECORD` | `TO RECORD` |

`counterscreen.fold.adapter.objective_has_an_input` applies this rule to an
adapter's declaration, so the decision is made by code against a declaration
rather than by recollection.

## Throughput

| Measurement | Seconds | Notes |
|---|---|---|
| Co-folding, truncated construct (~190 residues) | 64 wall clock, about 22 in the prediction step | Boltz-2, one T4, no MSA, one sample; 179 residues. Peak GPU memory about 2.7 GB (sampled every 2 s). The wall clock includes model loading. Plumbing input, not the real construct. |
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

Run the **same input five times** and record the spread of every confidence
metric. That spread is the **campaign noise floor**: it sets G4's denominator
together with each design's own seed SD, sets the ranking tie tolerance on its
own, and is the tolerance band for CI assertions on GPU stages
(`PREREGISTRATION.md` §5, amendments A6 and A9).

| Metric | Mean | SD | n |
|---|---|---|---|
| `TO RECORD` (the registered floor, from the real control-panel constructs) | | | 5 |

**Correction, 12 Dec.** The KRAS sequence in cells 4 to 6 had been typed from memory and differed from UniProt at six residues besides the intended G12D (151, 153, 165 to 168). It is now taken from UniProt and checked by a test. Every number from cells 4, 5 and 6 on this sheet was produced with the old sequence. They still show the pipeline works and that interface metrics are noisy, but they should be re-run with the corrected sequence before anyone quotes them.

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

Record it as a `counterscreen.core.noise.NoiseFloor`, which requires the metric
name, the SD, the repeat count and a source pointing back at this sheet. There
are no defaults: a gate cannot run against a floor nobody measured, and an SD
of zero is refused as a failed measurement rather than taken as a perfectly
reproducible model. `DECISIONS.md` D-5 carries the argument for the maximum.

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
