# Changelog

All notable changes to this project are recorded here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/). `BUILD_JOURNAL.md`
remains the record of defects and their diagnoses; `FINDINGS.md` records
measurements that changed a decision.

Dates are 2026. History before this file existed is reconstructed from the
git log and `PREREGISTRATION.md` amendments.

## [Unreleased]

### Added
- V2 mutation check (`scripts/verify/v2_mutation_check.py`, record in `benchmarks/v2_mutation_check.json`). Adds 27 deliberate defects one at a time to the margin, noise-gate and ipSAE code and reports how many the tests catch. First run: 23 of 27 killed. The four survivors (gate limit exactly met, repeated seed, quartile method, PAE exactly at the cutoff) each got a test. Second run: 27 of 27 killed. Also added: property tests for ipSAE (flank padding, a third chain, chain labels, residue order; `TRAPS.md` T-04) and a planted-effect and planted-null test through the margin and noise gate (false pass under 1 percent, detection over 99 percent at five noise units, limits fixed before the run). `VERIFICATION_PLAN.md` V2 rewritten: the margin already had property tests, so the new work is the mutation score that `PROTOCOL.md` section 12.4b requires and had not been computed. Tests that need the statistics code moved to V3. Gate G3, control provenance and raw-results immutability mutants are not covered.
- `TRAPS.md`: catalogue of evaluation traps. Nine come from the literature (interface-similarity leakage, decoy property bias, negatives from another source, flank-length dependence of confidence scores, memorised structures, length-skewed data, cross-validation against blind sets, tuning against decoys, benchmark overlap with training data), each with its sources. Ten were met in this project (control seeded with the answer, decoy in another state, value right for the wrong reason, transposed PAE, numbering offset, missing coordinates read as flexibility, threshold set after data, seeds as samples, a false independence claim, tests that cannot see real data). Sources were read as search excerpts only. The catalogue is extended as new traps come up.
- V1 reference check of ipSAE (`scripts/verify/v1_ipsae_reference_check.py`, tests in `tests/unit/test_v1_ipsae_check.py`). On saved ESMFold2 structures and PAE files it computes ipSAE for every ordered chain pair with our code, a new pure-Python version written from the published definition, and the authors' `ipsae.py` (pinned by SHA-256, unchanged, PAE copied into the Boltz npz layout). Pass limit 0.0001, as in cell 7. It stops on any disagreement, on a PAE and structure of different size, and on an unpinned script. Run once on a synthetic three-chain file against the real script: all six pairs agree within 3e-7. Not yet run on real ESMFold2 output (needs the cell 11 files). The earlier statement that our ipSAE is independent of the authors' script was wrong: it was written after reading that script. The docstring, `OPEN_GAPS.md` and `VERIFICATION_PLAN.md` now say so, and the V1 tolerance in the plan changed from 0.001 to 0.0001 before any real run.
- Kaggle cell 15 pairing fix for 8K4T, 8K4V and 8K50. Their HLA chain is numbered from 25 (UniProt style); 7OW3, 7OW4, 7OW5, 7OW6 and 9WVE number it from 1. The offset of 24 was beyond the shift search (10 places) and the copy residues were cut at number 180 before pairing, so only 16 of 180 letters matched by chance. Pairing now uses every heavy-chain residue of the copy and a shift search of 50 places in either direction, with the 0.9 shared-residue floor unchanged. The spread between copies of one file, which enters amendment A16, still uses the original residue set and is unchanged. The first Kaggle run gave a copy spread of 1.94 A and case 1; the 7OW results do not depend on this change.
- Kaggle cell 15 control changed after the first real run. The audit control judged all peptide residues outside 5 to 7 against 2.0 A and stopped on two 7OW3 copies (2.11 and 2.01 A at residue 8). Per-residue values showed the deviation growing from about 0.3 A at the anchors to 2 A at residue 8. The control now judges the anchor residues (1 to 3 and 9 to 10) with the same 2.0 A limit and prints every residue. The change was made after the data were seen; the per-residue table is in the GPU benchmark sheet. No threshold of A15 or A16 changed.
- Kaggle cell 15 data audit, run before any fold: per-copy sequence match and numbering shift against the construct; a control comparing each construct crystal with its free copies at the peptide ends; the superposition RMSD checked against a closed-form value and Biopython; the structure name in comparison errors. The cell stops before folding if the audit fails. No threshold of A15 or A16 changed.
- Kaggle cell 15 fix: the first Kaggle run stopped after the folds, because one chain was compared with the construct by residue number and the numbering did not agree. Residues are now paired by letter, allowing a shift of up to 10 places in numbering, and the shared-residue floor of 0.9 is unchanged. A comparison failure in the report-only structures is now recorded as "not comparable" and does not stop the cell. No threshold of A15 or A16 changed.
- `OPEN_GAPS.md`: 13 duplicated rows removed (a branch update merged two versions of the file). Each gap now appears once, with the status that points to its step in `VERIFICATION_PLAN.md`. The power row now states what A14 section 9 already registers (a simulation under assumed values, not yet re-derived on real data) instead of saying no power analysis exists.
- `VERIFICATION_PLAN.md`: the order and criteria for checking the code, data and conclusions (ipSAE reference check, known-answer tests, falsifiability and power, re-audit of earlier cells, provenance and literature, independent review).
- `OPEN_GAPS.md`: a list of known gaps, caveats and unverified items, with why each matters and what closes it.
- GPU benchmark sheet: cell 15 result. Amendment A16 gives case 1: 0 of 5 wild-type folds are displaced from the closest usable free 7OW3 copy (0.88 to 1.65 A at residues 5 to 7, limit 2.0 A), so the platform-only construct is kept and `SETUP.md` section 2.5 records it. The G12D arm is not testable (7OW4 has no coordinates for residues 5 and 6). Limits recorded: the copy spread is 1.94 A against a limit of 2.0 A; against the other usable copy 2 of 5 folds would be displaced; 9WVE and 9WVF place the peptide middle differently from 7OW3; 8K4T, 8K4V and 8K50 were not compared in this run.
- Amendment A16: handles peptide residues missing in the free pMHC crystals. 7OW4 (G12D) has no coordinates for residues 5 and 6 in any copy, and two of four 7OW3 copies lack residues 5 to 7. The G12D arm is not testable; the decision uses the five wild-type folds with thresholds scaled from A15. Registered before any prediction was compared with the free crystals.
- Kaggle cell 15: compares the cell 14 constructs (seeds 101 to 105, both peptides) with the free pMHC crystals 7OW4 and 7OW3, which hold no TCR. Follows amendment A16: only crystal copies that record peptide residues 5 to 7 are used; 7OW4 has none, so the G12D arm is not testable and the decision uses the five wild-type folds. Reports the recorded residues, B-factors and occupancy of each copy, and a backbone-only comparison with the free 10-mer structures of other G12 variants (8K4T, 8K4V, 8K50, 9WVE, 9WVF). Run on Kaggle; result in the GPU benchmark sheet.
- Amendment A15: registers the ipSAE direction rule (larger of the two directions as the primary score, both reported) and the rule for the screening construct (a comparison with the free pMHC crystals 7OW3 and 7OW4, with fixed thresholds). Registered before the comparison exists.
- GPU benchmark sheet: cell 14 result. Peptide displacement at residues 5 to 7 in ESMFold2 is the same for G12D (4 of 5 folds) and wild type (5 of 5); by the fixed rule it does not depend on the peptide, at the edge of the rule. The pMHC-only ipSAE noise floor is recorded for both directions, with the limits (n = 5, one-residue construct length difference, possible TCR-bound crystals).
- Kaggle cell 14: paired platform-only test of the 7OW6 (G12D) and 7OW5 (wild-type) peptides in ESMFold2, five seeds each. Each prediction is compared with its own crystal. Rule fixed in the file header: the displaced placement of residues 5 to 7 depends on the peptide if the displaced fractions differ by at least 0.6, does not depend if they differ by at most 0.2, otherwise unresolved. Also reports a pMHC-only noise floor for ipSAE in both directions (not the project margin). Run on Kaggle; result in the GPU benchmark sheet.
- GPU benchmark sheet: per-residue peptide deviations from the cell 13 rerun. The peptide ends are within 0.4 A in every fold; the poor placements are a 1.5 to 4.2 A displacement of residues 5 to 7, largest at residue 6 (the G12D aspartate). The same pattern occurs in all three platform-only folds and two of three folds with beta-2 microglobulin. A rerun in a separate session reproduced every value except seconds.
- Kaggle cell 13 also prints the CA deviation of each peptide residue for every fold, so the two peptide outcomes (about 0.4 A and about 1.6 A) can be told apart by where the peptide moves.
- Kaggle cell 13: tests whether beta-2 microglobulin matters for the peptide in ESMFold2. Folds the 7OW6 platform + peptide with and without beta-2 microglobulin for three seeds (paired by seed) and compares peptide CA RMSD against the crystal. Rule fixed in the file header: it matters if the gain is at least 0.5 A in every seed; mixed results are unresolved. Cell 12 gave 1.8 A without and 0.3 to 0.4 A with it, from one fold each. Run on Kaggle; result in the GPU benchmark sheet.
- GPU benchmark sheet: cell 13 result (T4). Peptide CA RMSD gain from beta-2 microglobulin per seed: +0.22, +1.36, +0.11 A; the rule needed 0.5 A in every seed, so the call is unresolved. Platform + peptide gives 1.7 to 1.8 A every time. With beta-2 microglobulin it is 0.38 A in one seed and about 1.6 A in two. ptm and iptm do not separate the two outcomes. The cell 12 reading that beta-2 microglobulin brings the peptide within 0.4 A came from single folds and is qualified in the sheet.
- Kaggle cell 13: tests whether beta-2 microglobulin matters for the peptide in ESMFold2. Folds the 7OW6 platform + peptide with and without beta-2 microglobulin for three seeds (paired by seed) and compares peptide CA RMSD against the crystal. Rule fixed in the file header: it matters if the gain is at least 0.5 A in every seed; mixed results are unresolved. Cell 12 gave 1.8 A without and 0.3 to 0.4 A with it, from one fold each. Run on a T4: unresolved.
- GPU benchmark sheet: ESMFold2 size ladder on 7OW6 constructs (cell 12, T4). 190 residues: 86 s, 7.5 GiB. 385: 386 s, 8.9 GiB. 616 (platform + peptide + TCR): 1094 s, 12.1 GiB. 811 (full pMHC + TCR): out of memory. Time grows as residues to the power 2.1 to 2.2. Peptide CA RMSD is 1.8 A without beta-2 microglobulin and 0.3 to 0.4 A with it; the TCR is placed within 2.4 A. ipSAE differs by up to 1.8 times between the two directions of one pair. PAE orientation difference +0.16 on all three complexes. Limits: one fold per rung, training-data overlap not recorded.
- Kaggle cell 12: folds real constructs from 7OW6 in four sizes (platform + peptide, full pMHC, platform + peptide + TCR, full pMHC + TCR; up to about 740 residues) once each in deterministic mode and stops at the first out-of-memory. Reports seconds, peak GPU memory, ptm, iptm, CA RMSD against the crystal for the MHC, peptide and TCR placement, ipSAE in both directions, and the cell 11 orientation comparison on each complex. Purpose: find what fits on a T4 before a noise floor is measured on the 7OW6 TCR, the only foldable control. Run on a T4: three of four rungs fit.
- GPU benchmark sheet: PAE orientation confirmed with cell 11. For three seeds, PAE correlates better with the true aligned error computed from 7OW5 than PAE transposed does (rho 0.665 to 0.675 against 0.543 to 0.549; difference 0.118 to 0.132, intervals above 0.05). Platform CA RMSD 0.4 A, peptide CA RMSD about 2 A. ipSAE on a real complex is 0.49 (platform to peptide) and 0.92 (peptide to platform). Limits: one complex, three seeds of one input, residue bootstrap.
- Kaggle cell 11: tests which index of the ESMFold2 PAE matrix is the aligned residue. Folds the 7OW5 HLA platform (residues 1 to 180) with the wild-type peptide for three seeds in deterministic mode, computes the true aligned error from the crystal (one backbone frame per residue), and compares it with PAE and PAE transposed (Spearman correlation, bootstrap over residues). The decision rule is fixed in the file header: rows aligned if the difference is at least 0.05 and its interval is above 0, columns aligned if the reverse, otherwise unresolved; seeds must agree. Also reports platform and peptide RMSD and ipSAE. Run on a T4: all three seeds call rows aligned.
- GPU benchmark sheet: PAE orientation for ESMFold2 read from sources (AlphaFold definition, the author's `ipsae.py` indexing, ESMFold2 `_pair_scores`): rows are the aligned residue, columns the scored residue. Confirmed against the 7OW5 crystal structure by cell 11 (see below).
- GPU benchmark sheet: ESMFold2 on a T4 (cells 9 and 10). Fits (7.29 GiB), about 75 s per fold. Same-seed drift is 17% of the seed spread by default and 7% with LM dropout off; PyTorch deterministic mode removes it (identical PAE, ptm, iptm over three folds, 78 s per fold). Drift is concentrated at the interface. No PAE logits on the result. ipSAE was 0 for all folds on the stand-in input.
- Kaggle cell 10: measures ESMFold2 reproducibility in arms (same seed x5, different seeds, LM dropout off, deterministic mode, 200 sampling steps, prepared-input comparison). `fold()` applies LM dropout 0.3 at inference by default, which the cell-9 probe used. Run on Kaggle; result in the GPU benchmark sheet.
- Cell 9 result on a T4 (17 Dec): ESMFold2 loads and folds (peak 7.29 GiB, 92 s then 75 s at 100 sampling steps); the result holds ptm, iptm, a 179x179 PAE and per-chain-pair ipTM, and no PAE logits; the same seed gave a largest PAE difference of 0.99 A between two folds.
- Kaggle cells 8 and 9: cell 8 installs `esm` (ESMFold2) in its own Python 3.12 environment; cell 9 folds the plumbing input once in a child process and reports load and fit, seconds, peak GPU memory, what the result holds (ptm, iptm, PAE matrix, per-chain-pair ipTM) and whether a seed reproduces. Source reading shows the public result carries the averaged PAE but not the PAE logits. Run on Kaggle; result in the GPU benchmark sheet.
- GPU benchmark sheet: cell 7 result (13 Dec). Our ipSAE agrees with the author's `ipsae.py` on all 9 saved Boltz predictions (gap below 0.000001). ipSAE varies a lot between seeds on the plumbing input (maximum 0.01 to 0.57). Seeds reproduced across two sessions.
- Kaggle cell 7: runs our ipSAE and the author's `ipsae.py` (downloaded, unchanged) on every PAE file saved by cells 4 to 6 and prints both with a verdict per prediction (agree within 0.0001, swapped direction, or differ). The parser for the script's output table is written from memory of its format and reads columns by header name; if it finds no table it prints the raw output.
- GPU benchmark sheet: cells 4 to 6 re-run on 13 Dec with the corrected KRAS sequence. All cell 5 checks pass; seeds reproduce exactly; ipTM ranged 0.48 to 0.87 across five seeds. The 10 Dec block is kept as history.
- `counterscreen.fold.boltz.BoltzAdapter`: Boltz-2 behind the common `fold()` interface. Builds
  the YAML (target chains, then the binder last, no MSA), runs `boltz predict` with a fixed seed
  and `--write_full_pae`, and returns a `FoldResult` with the scores, the PAE matrix, one chain
  label per matrix row, the coordinates and the weights hash. `FoldResult` gained optional `pae`
  and `residue_chain_ids` (checked for consistency) so ipSAE can be computed from a result.
  Tested with a stand-in for the Boltz process; not yet run against real Boltz output, and file
  names under `predictions/` are those seen in the earlier runs.
- `counterscreen.score.ipsae`: ipSAE from a PAE matrix and chain ids (per-residue d0 from the
  number of partners under the PAE cutoff, mean over those partners, maximum over residues;
  both directions and their maximum). Tested against a loop version of the definition and
  hand-worked cases. Written from the author's reference script as read through a fetch tool,
  not from the script text, and not yet compared with its output on a real prediction.
- Tests for the decisions each Kaggle cell makes (cells 0 to 6, outside calls stubbed), taking
  cell coverage from 29% to 88%, and a CI check that every `cell*.py` appears in the coverage
  report and reaches 80% on its own (`scripts/check_cell_coverage.py`, `make cov-cells`).
- GPU benchmark sheet: first look at the noise floor (cell 6, 10 Dec). A seed reproduces exactly;
  ipTM varies by SD 0.11 across seeds and pTMEnergy by SD 0.16, while pTM and pLDDT vary
  by about 0.01. Plumbing input, not the floor to register.
- Kaggle cell 6: six seeded predictions of one input to measure the spread of each
  confidence metric and to test whether a seed reproduces a result.
- GPU benchmark sheet: cell 5 result (6 Dec). The saved PAE logits reproduce Boltz's PAE file and
  ipTM, chain order confirmed, pTMEnergy obtainable. Two identical-input runs gave ipTM
  0.786 and 0.603, noted as an early warning for the noise floor.
- Kaggle cell 5 and `counterscreen.score.ptm_energy`: save Boltz's PAE logits through a
  wrapper (Boltz is not edited) and compute pTMEnergy from them, with checks against
  Boltz's own PAE and ipTM (DECISIONS.md D-8).
- GPU benchmark sheet: first measured Boltz prediction (179 residues, T4): about 22 s in the
  prediction step, 64 s wall clock, peak memory about 2.7 GB. Full PAE matrix is written;
  no ipSAE and no pTMEnergy are emitted.
- Kaggle cell 4: one timed Boltz prediction on a plumbing input, with a pTMEnergy and
  PAE-file check, for the GPU benchmark sheet.
- GPU benchmark sheet: Boltz 2.2.1 install and source inspection recorded (3 Dec). Confidence
  outputs seen in source only; to be confirmed on the first prediction.
- `CHANGELOG.md` (this file).
- `SETUP.md` restored. It had been removed while 28 references to it remained.
- Amendment A14 (29 Nov): research hypotheses RH1 to RH3 and analysis RA1, win
  rules that depend on the number of pairs, a shuffled-label check and a fixed
  feature list (`docs/amendments/A14_research_hypotheses.md`).
- Requirements E-14 to E-17 (pending), decision D-7, and `METHODS.md` §8.1b.
- Source-verification rule in `DATA.md`, and two unconfirmed binding-only
  datasets in its sources table.

### Changed
- `SETUP.md` and the GPU benchmark sheet: ESMFold2 is a real release (MIT, single-sequence Fast variant, complexes supported, source computes a PAE matrix and logits). The earlier "may not exist" note is replaced. Not yet run, so T4 fit and PAE orientation are open.
- `boltz` added to the mypy missing-imports list, because it is installed only
  in the notebook environment and never in the project's own environment.
- Kaggle cell 2 installs Boltz in an isolated Python 3.12 environment instead
  of the notebook's Python 3.13, and cell 3 reads it from there
  (`BUILD_JOURNAL.md` ISSUE-013).

### Fixed
- Kaggle cell 7 no longer ends with a red `SystemExit: 0` traceback in a notebook; it uses the same exit guard as the other cells.
- The KRAS sequence in cells 4 and 5 was typed from memory and differed from UniProt at six
  residues besides G12D. It now comes from UniProt P01116 and `test_plumbing_input.py`
  checks it. Earlier numbers used the old sequence and are flagged for a re-run.
- Cell 4 crashed when listing arrays in an unrelated output file; it now reads only
  the prediction files.
- Kaggle cell 3 no longer treats a present but unrunnable Boltz environment as a
  verdict on Boltz; it says to run cell 2 again (`BUILD_JOURNAL.md` ISSUE-031).
  Cell 2 can be re-run over an existing environment, and cell 1 no longer gives
  advice that cell 2 made stale.
- Formatting of `scripts/kaggle/cell1_resolve.py`, which failed `make lint`.
- Wording only: the approval line of amendment A14 and one entry in
  `AGENT_ERRORS.md` no longer refer to a person by role. No rule, threshold or
  hypothesis changed.

## [0.5.x] — 2 to 5 November

### Added
- Specification v0.5: `PROTOCOL.md`, `DESIGN.md`, `METHODS.md`,
  `PREREGISTRATION.md`, `REFERENCES.md` (2 Nov).
- Pre-registration amendments A1–A6 (2 Nov), A7–A8 (3 Nov), A9–A10 (4 Nov),
  A11–A13 (5 Nov).
- Packages: `targets`, `geometry`, `fold`, `score`, `rank`, `evaluate`,
  `analyze`, `biophys`, `report`, `generate`, `sequence`, `core`.
- Stage −1 control catalogue loaded from `controls.yaml`.
- `FINDINGS.md` F-1 to F-23, `AGENT_ERRORS.md`, `BUILD_JOURNAL.md`,
  `DECISIONS.md`, `REQUIREMENTS.md`, `DATA.md`.
- Kaggle cells as runnable files in `scripts/kaggle/` (5 Nov).
- Snakefile, CI workflow, Dockerfile, claim checker.

### Changed
- G8 moved to the front of the gate cascade (A10).
- Specification file `CLAUDE.md` renamed `PROTOCOL.md`.

### Fixed
- G0 chain-break, clash, chirality and bond-geometry rules (F-9, F-11, F-12,
  F-21).
- Sequence extraction across unmodelled gaps (ISSUE-028).
