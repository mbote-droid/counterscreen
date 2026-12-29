# SETUP.md — Acquisition and Preparation

**Spec version 0.5** · part of the set with `PROTOCOL.md`, `DESIGN.md`, `METHODS.md`, `PREREGISTRATION.md`, `REFERENCES.md`

> This file covers where things come from and how they are prepared. The scientific reasoning is in `PROTOCOL.md`. Links marked `unverified` have not been confirmed to resolve.

---

## 1. Files already on disk

These were downloaded in advance. Each is confirmed present and parseable before use.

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

Four structure sets are produced. Each is written to `campaigns/kras-g12d-pmhc/targets/` with provenance recorded.

### 2.1 T+ — the binding target

From **7OW6**: chains A (HLA-A\*11:01 heavy chain), B (β2-microglobulin) and C (peptide `VVVGADGVGK`) are kept. **All TCR chains are deleted.**

### 2.2 D1 — wild-type decoy

From **7OW5**, same treatment. The peptide is `VVVGAGGVGK`.

> **D1 uses the real 7OW5 coordinates and is not built by mutating T+ in silico.** An in-silico mutation would bias the comparison toward our own repacking rather than toward crystallographic reality.

### 2.3 D2 — peptide-free decoy

From **7OW6**: the peptide chain is deleted; heavy chain and β2m are kept.

`METHODS.md` §9 records that this models the empty groove using peptide-bound geometry, and that the real empty groove may differ.

### 2.4 D3–D5 — optional variant decoys

From the Zhu et al. structures: G12V, G12C, G12R. Same treatment as T+. They are built only if the GPU benchmark shows budget for them.

### 2.5 Truncated screening construct

An α1/α2 platform + peptide construct of roughly 180 residues is used for all screening stages. β2m and the α3 domain are dropped. Whether β2m stays dropped is decided by the rules in amendments A15 and A16, after a comparison with the free pMHC crystals 7OW3 and 7OW4.

Result of that comparison (cell 15, recorded in `benchmarks/gpu_benchmark.md`): case 1. None of the five wild-type predictions is displaced from the closest usable free crystal copy (largest deviation at residues 5 to 7: 0.88 to 1.65 A, limit 2.0 A). β2m therefore stays dropped. The call is close to the rule's edge (copy spread 1.94 A against 2.0 A), the G12D arm could not be tested because 7OW4 has no coordinates for residues 5 and 6, and the free-state reference is not a single shape across crystals. These limits are carried into the write-up.

The truncation boundaries are recorded in `config.yaml`. **After truncating, the peptide and groove geometry is verified unchanged relative to the full structure** by aligning and reporting RMSD over the retained region.

Finalists are re-scored on the complete three-chain complex.

### 2.6 Mandatory assertions after preparation

These are implemented as tests, not as one-off checks:

- **Disulfides present.** The HLA α2 domain and β2m each carry structural disulfide bonds. The assertion is that they survive stripping, truncation and any re-protonation. If they are dropped, every downstream number is computed on a subtly wrong target.
- **Chain composition correct** for each of T+, D1, D2.
- **Peptide sequence matches** the expected string exactly, per target.
- **No TCR atoms remain** in any prepared target.

---

## 3. Control panel preparation

### 3.1 Extract from the Liu et al. supplement

Supplementary Table 1 lists on-target and off-target peptides per design. Extracted fields: binder name, binder sequence, allele, on-target peptide, off-target peptides, and the reported outcome.

### 3.2 The critical finding (recorded in `METHODS.md` §6)

Residue differences between each on-target and off-target pair, counted:

| Case | On-target | Off-target | Differences |
|---|---|---|---|
| **CTNNB1 (S5F), A\*03:01** | `TTAPFLSGK` | `TTAPSLSGK` | **1** |
| SARS-CoV M, A\*02:01 | `GLMWLSYFV` | `GLAWLSLFV` | 2 |
| MAGE-A3, A\*01:01 | `EVDPIGHLY` | `ESDPIVAQY` | 4 |
| Others | — | — | 3 to 7 |

> **Only one case in the panel is a true single-residue discrimination: CTNNB1 S5F.** It is a point-mutant neoantigen against its wild-type counterpart, which is structurally the same problem as KRAS G12D versus wild type.
>
> **Consequences, recorded in the methods:**
> 1. The CTNNB1 S5F binder is the single most informative positive control and its result is **reported separately** from the panel aggregate.
> 2. The remaining ten test multi-residue discrimination, which is an **easier task** than the campaign's. The limitation is stated in `METHODS.md` §6 and §9.
> 3. The panel alone does **not** reach the registered floor of 5 positive controls at single-residue difficulty (`PREREGISTRATION.md` §6b). **Supplementary single-residue controls from §4.2 below are therefore required.**
> 4. None of the Liu designs target A\*11:01. They were designed for A\*01:01, A\*02:01, A\*03:01 and C\*07:02. The panel establishes that a metric resolves peptide identity; it does not establish that it resolves one residue on our allele.

### 3.3 Negative panel

The negative panel is built from: scrambled sequences of the positive controls, reversed sequences, binders or TCRs specific for unrelated pMHC complexes, and one binder deliberately targeting the α1/α2 helices away from the peptide.

The expected failure gate for each is registered per `PREREGISTRATION.md` §4b.

### 3.4 7OW4 density verification

Which peptide residues of 7OW4 have coordinates is checked directly in the structure. The challenge page states positions 5 and 6 are absent; that statement is verified, not assumed, and the result is recorded.

The check matters because it underlies the project's strongest candidate finding (`PROTOCOL.md` §12.3): the discriminating residue is experimentally undetermined in the unbound state. No argument is built on an unchecked fact.

### 3.5 Provenance

Every control sequence is recorded in `campaigns/kras-g12d-pmhc/controls/PROVENANCE.md` with: source, accession or table reference, allele, on-target peptide, off-target peptides, residue-difference count, and expected outcome.

---

## 4. Further acquisitions

### 4.1 Models and tools

Tools are cloned or installed, not forked.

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

> **`ESMFold2` is a real release (checked 13 Dec 2026).** Biohub publishes it at `github.com/Biohub/esm` (code and weights under MIT, with a third-party notice file) and on Hugging Face as `biohub/ESMFold2` and `biohub/ESMFold2-Fast`. The Fast variant is single-sequence (no MSA). It folds multi-chain complexes. Its source (checked at commit `0e49787`, 4 Dec 2026) computes a full PAE matrix (`pae`, expected error 0 to 32 angstroms from 64 bins, per token) and the PAE logits, exposed through an `include_pae` option and a per-token `chain_id` on the result, so the §5 pass condition looks satisfiable. **Not yet confirmed by running it:** the PAE orientation (which index is the aligned residue), that the logits reach the public API, and whether the model fits a T4 (the README says it is built on the 6B-parameter ESMC encoder, and its GPU extras use flash-attention kernels aimed at newer GPUs).

### 4.2 Databases for supplementary single-residue controls and the §12.2 evaluation set

Required, for the reason in §3.2 above.

| Source | URL | Confidence |
|---|---|---|
| VDJdb | `vdjdb.cdr3.net` · `github.com/antigenomics/vdjdb-db` | high |
| IEDB | `iedb.org` | high |
| TCR3d | `tcrdb.ibbr.umd.edu` | medium — appeared in search, verify |
| STCRDab | Oxford OPIG group site | **unverified; current URL not confirmed** |
| ATLAS (TCR affinities) | Formerly `zlab.umassmed.edu/atlas/web/` | **dead, returns 404. Whether it moved or was retired is unconfirmed** |
| Proteinbase | `proteinbase.com` | high |

**Extraction target:** TCR–pMHC or binder–pMHC pairs where the same binder was tested against peptides differing by **one residue**, with a recorded binding outcome for each.

**The registered floor** (`PREREGISTRATION.md` §5b) is 40 labelled pairs, 4 distinct targets, 5 per target. If the floor is not met, the shortfall is reported, the partial set is published with provenance, and **no AUROC is reported**.

### 4.3 Reference data

- 3,766-binder meta-analysis supplementary data — bioRxiv `2025.08.14.670059`
- Proteinbase known binder and non-binder sets, including negative data

---

## 5. Install verification (before any science)

Every result is recorded in `benchmarks/gpu_benchmark.md`. Each line is pass or fail with the actual value.

| Check | Pass condition |
|---|---|
| Kaggle GPU available | Device name and memory recorded |
| RFdiffusion runs | One backbone produced end to end |
| ProteinMPNN runs | Sequences produced for that backbone |
| ESMFold runs | Monomer prediction produced |
| Protenix installs and runs | Complex prediction produced |
| Boltz installs and runs | Complex prediction produced |
| **Interface confidence metric available** | **ipSAE emitted directly, or PAE matrix plus chain assignments available so ipSAE can be computed. If neither, §7.1 has no input and the plan must change** |
| PyRosetta installs and licenses | Interface score produced, or fallback selected per `PROTOCOL.md` §7.3 |
| Foldseek installs, PDB database downloaded | TM-score returned against a known structure |
| binder-prescreen installs | `--skip-prior-art` runs clean on a test FASTA |
| Geometry tool selected | Runs on a fixture with a known clash and a known chain break |

### Timing benchmarks

- seconds per co-folding prediction, truncated construct
- seconds per co-folding prediction, full complex
- seconds per RFdiffusion backbone
- ESMFold throughput

### Noise floor

The **same input is run five times** and the spread of every confidence metric recorded. That spread is:
1. the `pooled SD` used in gate G4, and
2. the tolerance band for CI assertions on GPU stages.

All compute budgets derive from these numbers, not from estimates, using the formula and contingency ladder in `PROTOCOL.md` §10.

---

## 6. binder-prescreen — two modes

| Mode | Use |
|---|---|
| `--skip-prior-art` | Target-specific checks only, no database downloads. Fast; suited to iteration |
| Full | Requires reference databases built (PDB, SwissProt, PLAbDab, THPdb, Proteinbase, USPTO) and `PRESCREEN_DB_ROOT` set |

Full mode is required before any design is released. A clean `--skip-prior-art` run does not rule out public prior art.

Any verdict other than `pass` removes the design, and the next cluster representative is promoted.

---

## 7. Tool decisions

| Decision | Options | Recorded in |
|---|---|---|
| Geometry validator for G0 | MolProbity, or assemble from Biotite / MDAnalysis plus reference distributions. Chain-break and chirality checks are pure geometry and can be written directly in under an hour | `DESIGN.md` |
| Interface energetics | PyRosetta, or the open fallback: FreeSASA, Biotite, MDAnalysis, OpenMM, PRODIGY | `METHODS.md` §5 |
| Co-folding model | Protenix primary, Boltz fallback — decided by install success and throughput | `benchmarks/` |
| ESMFold versus ESMFold2 | ESMFold2 exists (see §4.1 note); not yet run on the T4 | `PROTOCOL.md` §6 |

---

## 8. Order of operations

1. Downloaded files confirmed present and parsing
2. 7OW4 density verification (§3.4)
3. Install verification (§5), with installs running in the background
4. Target preparation (§2) including all assertions
5. Control panel extraction and residue-difference counting (§3.1, §3.2)
6. Database acquisition for supplementary single-residue controls (§4.2)
7. Timing benchmarks and noise floor (§5)
8. Compute budget derived from measured numbers
9. `PREREGISTRATION.md` committed with the parameter-free rules, before any Stage −1 scoring
10. Stage −1 control panel
11. Go / no-go

Steps 9 and 10 are strictly ordered. Scoring before the pre-registration is committed voids it.

---

## 9. Reported results

- 7OW4 density: confirmed or not
- Which tools installed, which failed, which fallbacks were selected
- Whether a usable interface-confidence metric exists
- Measured seconds per prediction and the derived design budget
- Noise floor per metric
- Number of single-residue positive controls assembled, against the floor of 5
- Stage −1 result and the go / no-go decision
- G2 and G3 values produced by their registered derivation rules

Anything that failed is recorded in `FINDINGS.md`, not worked around silently.
