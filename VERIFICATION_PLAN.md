# VERIFICATION_PLAN.md — how the results are checked

This plan sets out how the code, the data and the conclusions of the study are
checked, and in what order. It sits next to `OPEN_GAPS.md`, which lists what is
still unchecked. The plan is written before the checks are run.

## Principles

- A check is written down before its result is seen. A tolerance is fixed
  before the two numbers are compared.
- Where possible a check uses a different route from the code it checks: an
  outside reference program, a closed-form value, or a known answer.
- A change to a check after its result is seen is allowed, but it is recorded
  in `CHANGELOG.md` with the reason. The control in cell 15 is an example.
- A hypothesis must be able to fail. For each one, the result that would
  falsify it is written down before any run.
- Checks run alongside the work, not after the conclusions.

## Order and reasons

The order follows what the other steps depend on. Every hypothesis uses the
score, so the score is checked first.

### V1. Reference check of ipSAE

Run the authors' own ipSAE script on the same saved structure and PAE files as
our code. Compare both directions and the larger of the two.

- Pass: the values agree within 0.001 (absolute) on every file.
- A failure means our implementation or the reference differs. The cause is
  found before any hypothesis runs.
- Reason for first place: ipSAE is the main score for RH1, RH3 and RA1.

### V2. Known-answer tests for the margin score

The margin is the target score minus the decoy score, from the same model and
seeds. Tests with a known answer:

- Identical target and decoy give a margin of exactly 0.
- Swapping target and decoy flips the sign and nothing else.
- A planted shift of known size is recovered within the seed noise.
- Shuffled labels show no signal (a permutation null).
- A positive control with real labels needs the labelled control panel and is
  added when that panel exists.

### V3. Falsifiability and power

For each of RH1, RH2, RH3 and RA1:

- State the result that would falsify it, in one sentence, before any run.
- Simulate power at the planned number of labelled pairs, for a range of effect
  sizes. If power is low, say so and do not run it as a test.
- Check which metrics are valid when the labels are skewed (many more
  non-binders than binders). Report precision, recall and PR-AUC, not accuracy.

This step needs the statistics code (bootstrap, Holm correction,
leave-one-target-out, Bayesian model), which is not yet written.

### V4. Re-audit of earlier cells

Cells 12 to 14 use the same geometry code as cell 15. Re-run them with the
crystal-against-crystal control and the superposition check from the cell 15
data audit. Extend the control to the report-only structures.

### V5. Provenance and literature

- Provenance manifest: for every input file, the source, retrieval date,
  version, checksum and licence. Raw files are not edited.
- Literature log: for every search, the query, the date, the sources read and
  the numbers extracted that are comparable with ours. A number is comparable
  only if the metric and the data match.
- Read in full: the Zhu et al. paper and pTMEnergy Eqs. 7 and 8.

## Independent review

All code and checks so far were written by one assistant. That shares blind
spots. A reviewer pass is added in two stages.

- Now: reviewers with fixed roles read each result and the code behind it,
  using tools and cited sources. Roles: structural biology and pMHC,
  statistics, evaluation leakage, code correctness, reproducibility. A reviewer
  sees the code and the data, not the conclusion.
- Later, once the code is stable: test the reviewers. Plant known bugs and
  measure how many are found and how many false alarms are raised. Fine-tuning
  is considered only if that test shows it would help. A reviewer that only
  looks for faults can invent them, so false alarms are measured.

## Scale of the data platform

The provenance manifest and the literature log start as plain files with
checksums. A database is added when the log outgrows files. The platform is
sized to the data the study needs, then written up as a reusable template at the
end of the study.

## Status

| Step | Status |
|---|---|
| V1 reference check of ipSAE | planned |
| V2 known-answer tests | planned |
| V3 falsifiability and power | planned, needs the statistics code |
| V4 re-audit of cells 12 to 14 | planned |
| V5 provenance and literature | planned |
| Reviewer pass, stage one | planned |
| Reviewer test with planted bugs | later |
