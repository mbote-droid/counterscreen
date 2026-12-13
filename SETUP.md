# SETUP.md — Day-1 Acquisition and Preparation

**Spec version 0.5** · restored 29 November 2026 after removal from the repository; `CLAUDE.md` is now `PROTOCOL.md` · part of the set with `PROTOCOL.md`, `DESIGN.md`, `METHODS.md`, `PREREGISTRATION.md`, `REFERENCES.md`

> **Read `PROTOCOL.md` first.** This file covers only where things come from and what to do with them. All scientific reasoning is in `PROTOCOL.md`.
>
> **Addressed to the coding agent.** Imperative instructions throughout. Where a link is marked `unverified`, check it resolves before relying on it and report if it does not.

---

## 1. Files already on disk

The user has downloaded these. Do not re-download. Confirm each is present and parses before using it.

| File | Role |
|---|---|
| **Liu et al.** supplement and paper | Control binder panel for Stage −1 (`PROTOCOL.md` §5.0) |
| **7OW6** | T+ template — G12D pMHC with TCR bound |
| **7OW5** | D1 source — wild-type pMHC with TCR bound |
| **7OW4** | apo G12D — used only for the density verification in §3.4 |
| **7OW3**, **9UV8** | Cross-reference structures |
| Zhu et al. G12 mutant structures | Optional decoys D3–D5 |

---

## 2. Target preparation

Produce four structure sets. Write each to `campaigns/kras-g12d-pmhc/targets/` and record provenance.

### 2.1 T+ — the binding target

From **7OW6**: keep chains A (HLA-A\*11:01 heavy chain), B (β2-microglobulin), C (peptide `VVVGADGVGK`). **Delete all TCR chains.**

### 2.2 D1 — wild-type decoy

From **7OW5**, same treatment. Peptide should be `VVVGAGGVGK`.

> **Use the real 7OW5 coordinates. Do not build D1 by mutating T+ in silico.** An in-silico mutation would bias the comparison toward our own repacking rather than toward crystallographic reality.

### 2.3 D2 — peptide-free decoy

From **7OW6**: delete the peptide chain, keep heavy chain and β2m.

Record in `METHODS.md` §9 that this models the empty groove using peptide-bound geometry, and that the real empty groove may differ.

### 2.4 D3–D5 — optional variant decoys

From the Zhu et al. structures: G12V, G12C, G12R. Same treatment as T+. Only build these if the Day-1 benchmark shows budget for them.

### 2.5 Truncated screening construct

Build an α1/α2 platform + peptide construct, roughly 180 residues, for all screening stages. Drop β2m and the α3 domain.

Record the truncation boundaries in `config.yaml`. **After truncating, verify the peptide and groove geometry are unchanged relative to the full structure** — align and report RMSD over the retained region.

Finalists are re-scored on the complete three-chain complex.

### 2.6 Mandatory assertions after preparation

Write these as tests, not as checks you run once:

- **Disulfides present.** The HLA α2 domain and β2m each carry structural disulfide bonds. Assert they survive stripping, truncation and any re-protonation. If they are dropped, every downstream number is computed on a subtly wrong target.
- **Chain composition correct** for each of T+, D1, D2.
- **Peptide sequence matches** the expected string exactly, per target.
- **No TCR atoms remain** in any prepared target.

---

## 3. Control panel preparation

### 3.1 Extract from the Liu et al. supplement

Supplementary Table 1 lists on-target and off-target peptides per design. Extract: binder name, binder sequence, allele, on-target peptide, off-target peptides, and the reported outcome.

### 3.2 The critical finding — record this in `METHODS.md` §6

Count the residue differences between each on-target and off-target pair. The result:

| Case | On-target | Off-target | Differences |
|---|---|---|---|
| **CTNNB1 (S5F), A\*03:01** | `TTAPFLSGK` | `TTAPSLSGK` | **1** |
| SARS-CoV M, A\*02:01 | `GLMWLSYFV` | `GLAWLSLFV` | 2 |
| MAGE-A3, A\*01:01 | `EVDPIGHLY` | `ESDPIVAQY` | 4 |
| Others | — | — | 3 to 7 |

> **Only one case in the panel is a true single-residue discrimination: CTNNB1 S5F.** It is a point-mutant neoantigen against its wild-type counterpart, which is structurally the same problem as KRAS G12D versus wild type.
>
> **Consequences, all of which must be recorded:**
> 1. Treat the CTNNB1 S5F binder as the single most informative positive control and **report its result separately** from the panel aggregate.
> 2. The remaining ten test multi-residue discrimination, which is an **easier task** than the campaign's. State this limitation in `METHODS.md` §6 and §9.
> 3. The panel alone does **not** reach the registered floor of 5 positive controls at single-residue difficulty (`PREREGISTRATION.md` §6b). **Supplementary single-residue controls from §4.2 below are therefore required, not optional.**
> 4. None of the Liu designs target A\*11:01. They were designed for A\*01:01, A\*02:01, A\*03:01 and C\*07:02. The panel establishes that a metric resolves peptide identity; it does not establish that it resolves one residue on our allele.

### 3.3 Negative panel

Build from: scrambled sequences of the positive controls, reversed sequences, binders or TCRs specific for unrelated pMHC complexes, and one binder deliberately targeting the α1/α2 helices away from the peptide.

Register the expected failure gate for each, per `PREREGISTRATION.md` §4b.

### 3.4 7OW4 density verification — small task, do it early

Open 7OW4 and **confirm for yourself** which peptide residues have coordinates. The challenge page states positions 5 and 6 are absent. Verify rather than trust it, and record the result.

This matters because it is the project's strongest candidate finding (`PROTOCOL.md` §12.3): the discriminating residue is experimentally undetermined in the unbound state. Do not build an argument on a fact you have not checked.

### 3.5 Provenance

Record every control sequence in `campaigns/kras-g12d-pmhc/controls/PROVENANCE.md`: source, accession or table reference, allele, on-target peptide, off-target peptides, residue-difference count, and expected outcome.

---

## 4. Still to acquire

### 4.1 Models and tools

**Do not fork. Clone or install.**

| Tool | Source | Confidence |
|---|---|---|
| RFdiffusion | `github.com/RosettaCommons/RFdiffusion` | high |
| ProteinMPNN | `github.com/dauparas/ProteinMPNN` | high |
| AF2 initial-guess | `github.com/nrbennet/dl_binder_design` | high — reference implementation |
| Protenix | `github.com/bytedance/Protenix` | high |
| Boltz | `github.com/jwohlwend/boltz` | high |
| ESMFold | `github.com/facebookresearch/esm` | high |
| Foldseek (gate G9) | `github.com/steineggerlab/foldseek` | high |
| binder-prescreen | `github.com/adaptyvbio/binder-prescreen` | high — need v0.5 or later |

> **`ESMFold2` is a real release (checked 13 Dec 2026).** Biohub publishes it at `github.com/Biohub/esm` (code and weights under MIT, with a third-party notice file) and on Hugging Face as `biohub/ESMFold2` and `biohub/ESMFold2-Fast`. The Fast variant is single-sequence (no MSA). It folds multi-chain complexes. Its source (checked at commit `0e49787`, 4 Dec 2026) computes a full PAE matrix (`pae`, expected error 0 to 32 angstroms from 64 bins, per token) and the PAE logits, exposed through an `include_pae` option and a per-token `chain_id` on the result, so the §5 pass condition looks satisfiable. **Not yet confirmed by running it:** the PAE orientation (which index is the aligned residue), that the logits reach the public API, and whether the model fits a T4 (the README says it is built on the 6B-parameter ESMC encoder, and its GPU extras use flash-attention kernels aimed at newer GPUs). Run one prediction before relying on it.

### 4.2 Databases for supplementary single-residue controls and the §12.2 evaluation set

Required now rather than optional, for the reason in §3.2 above.

| Source | URL | Confidence |
|---|---|---|
| VDJdb | `vdjdb.cdr3.net` · `github.com/antigenomics/vdjdb-db` | high |
| IEDB | `iedb.org` | high |
| TCR3d | `tcrdb.ibbr.umd.edu` | medium — appeared in search, verify |
| STCRDab | Oxford OPIG group site | **unverified — find the current URL** |
| ATLAS (TCR affinities) | Formerly `zlab.umassmed.edu/atlas/web/` | **dead, returns 404. Find whether it moved or was retired. If retired, say so and proceed without it** |
| Proteinbase | `proteinbase.com` | high |

**What to extract:** TCR–pMHC or binder–pMHC pairs where the same binder was tested against peptides differing by **one residue**, with a recorded binding outcome for each.

**Check against the registered floor before building anything on it** (`PREREGISTRATION.md` §5b): 40 labelled pairs, 4 distinct targets, 5 per target. If the floor is not met, report the shortfall, publish the partial set with provenance, and **report no AUROC**.

### 4.3 Reference data

- 3,766-binder meta-analysis supplementary data — bioRxiv `2025.08.14.670059`
- Proteinbase known binder and non-binder sets, including negative data

---

## 5. Install verification — run before any science

Record every result in `benchmarks/day1_gpu_benchmark.md`. Each line is pass or fail with the actual value.

| Check | Pass condition |
|---|---|
| Kaggle GPU available | Device name and memory recorded |
| RFdiffusion runs | One backbone produced end to end |
| ProteinMPNN runs | Sequences produced for that backbone |
| ESMFold runs | Monomer prediction produced |
| Protenix installs and runs | Complex prediction produced |
| Boltz installs and runs | Complex prediction produced |
| **Interface confidence metric available** | **ipSAE emitted directly, or PAE matrix plus chain assignments available so ipSAE can be computed. If neither, §7.1 has no input and the plan must change before Day 2 — stop and report** |
| PyRosetta installs and licenses | Interface score produced, or fallback selected per `PROTOCOL.md` §7.3 |
| Foldseek installs, PDB database downloaded | TM-score returned against a known structure |
| binder-prescreen installs | `--skip-prior-art` runs clean on a test FASTA |
| Geometry tool selected | Runs on a fixture with a known clash and a known chain break |

### Timing benchmarks, same session

- seconds per co-folding prediction, truncated construct
- seconds per co-folding prediction, full complex
- seconds per RFdiffusion backbone
- ESMFold throughput

### Noise floor

Run the **same input five times** and record the spread of every confidence metric. That spread is:
1. the `pooled SD` used in gate G4, and
2. the tolerance band for CI assertions on GPU stages.

All compute budgets derive from these numbers, not from estimates. Apply the formula and contingency ladder in `PROTOCOL.md` §10.

---

## 6. binder-prescreen — two modes

| Mode | Use |
|---|---|
| `--skip-prior-art` | Target-specific checks only, no database downloads. Fast. Use while iterating |
| Full | Requires reference databases built (PDB, SwissProt, PLAbDab, THPdb, Proteinbase, USPTO) and `PRESCREEN_DB_ROOT` set |

**Full mode is mandatory before submission.** A clean `--skip-prior-art` run does not rule out public prior art.

Any verdict other than `pass` removes the design; promote the next cluster representative.

---

## 7. Open tool decisions — resolve on Day 1 and record

| Decision | Options | Record in |
|---|---|---|
| Geometry validator for G0 | MolProbity, or assemble from Biotite / MDAnalysis plus reference distributions. Chain-break and chirality checks are pure geometry and can be written directly in under an hour | `DESIGN.md` |
| Interface energetics | PyRosetta, or the open fallback: FreeSASA, Biotite, MDAnalysis, OpenMM, PRODIGY | `METHODS.md` §5 |
| Co-folding model | Protenix primary, Boltz fallback — decided by install success and throughput | `benchmarks/` |
| ESMFold versus ESMFold2 | ESMFold2 exists (see §4.1 note); confirm it runs on the T4 before relying on it | `PROTOCOL.md` §6 |

---

## 8. Day-1 order of operations

1. Confirm downloaded files present and parsing
2. **7OW4 density verification** (§3.4) — small, do it while other things install
3. Install verification (§5) — run installs in background while continuing
4. Target preparation (§2) including all assertions
5. Control panel extraction and residue-difference counting (§3.1, §3.2)
6. Database acquisition for supplementary single-residue controls (§4.2)
7. Timing benchmarks and noise floor (§5)
8. Derive the compute budget from measured numbers
9. **Commit `PREREGISTRATION.md`** with the parameter-free rules — before any Stage −1 scoring
10. Stage −1 control panel
11. Go / no-go

Steps 9 and 10 are strictly ordered. Scoring before the pre-registration is committed voids it.

---

## 9. Report back after Day 1

- 7OW4 density: confirmed or not
- Which tools installed, which failed, which fallbacks selected
- Whether a usable interface-confidence metric exists
- Measured seconds per prediction and the derived design budget
- Noise floor per metric
- Number of single-residue positive controls assembled, against the floor of 5
- Stage −1 result and the go / no-go decision
- G2 and G3 values produced by their registered derivation rules

Anything that failed is recorded in `FINDINGS.md`, not worked around silently.
