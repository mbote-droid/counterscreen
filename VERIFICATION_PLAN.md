# VERIFICATION_PLAN.md — how the results are checked

This plan sets out how the code, the data and the conclusions of the study are
checked, and in what order. It sits next to `OPEN_GAPS.md`, which lists what is
still unchecked. The plan is written before the checks are run.

## Relation to amendment A14

Amendment A14 (section 7) already registers safeguards: shuffled-label runs,
planted traps, a planted effect and a planted null, an independent
re-implementation of the key metric from the written specification, review by
a different AI model family or by a human, sequence-similarity splits, and a
training-overlap check. Section 9 registers parameters, including a power
simulation (minimum effect by sample size, assumed baseline AUROC 0.65, score
correlation 0.5), 1,000 shuffled-label runs with a 5% false-win limit, and Holm
correction over three hypotheses. This plan carries those out and adds to them.
It changes none of the registered rules.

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

The authors' ipSAE script was already compared with our code on 9 Boltz
predictions (`benchmarks/gpu_benchmark.md`, cell 7). They agreed within
0.000001. V1 closes what that left open.

- **ESMFold2 output.** Run the same pinned script (SHA-256 `10cf9b08...`,
  unchanged) on saved ESMFold2 structures and PAE files. The script reads an npz
  only in the Boltz layout, so the PAE values are copied into that layout
  without change.
- **Three chains.** Check the peptide against the heavy chain and against the
  TCR chains. The Boltz check used two chains only.
- **A second implementation written from the definition.** Our code was written
  after reading the authors' script, so it is not independent of it. A short
  pure-Python version is written from the published definition (a minimum d0 of
  1, no floor on the residue count) and compared with both.
- Script: `scripts/verify/v1_ipsae_reference_check.py`. Input: the three
  structures and the PAE file saved by cell 11.
- Pass: the three values agree within 0.0001 (absolute) for each direction on
  every chain pair and fold. This is the tolerance cell 7 used.
- A failure means our code, the new version or the reference differs. The cause
  is found before any hypothesis runs.
- Limit: all three follow the same published definition. Agreement shows the
  code matches the definition, not that the definition is right.
- Limit: the second version was written by the same assistant that wrote the
  first. The review by a different model family or a human (A14 section 7)
  is still needed.
- Reason for first place: ipSAE is the main score for RH1, RH3 and RA1.

### V2. Known-answer tests and a mutation check for the margin score

The margin is the target score minus the decoy score, from the same model and
seeds. Property tests for antisymmetry, a margin of 0 against itself, monotone
gates and shift invariance already exist (`tests/property/`). V2 adds:

- **Mutation check** (`PROTOCOL.md` section 12.4b, level 1).
  `scripts/verify/v2_mutation_check.py` adds one deliberate defect at a time to
  the margin, noise-gate and ipSAE code, runs the covering tests, and reports
  the fraction of defects killed. A surviving defect is a missing test. The
  first run killed 23 of 27. The four survivors were a margin exactly on the
  gate limit, an arm that repeats a seed, the quartile method, and a PAE value
  exactly at the cutoff. A test was added for each. The second run killed
  27 of 27 (`benchmarks/v2_mutation_check.json`).
- **Planted effect and planted null** through the margin and the G4 noise
  gate (`tests/unit/test_planted_effect.py`). The planted margin is recovered.
  A null passes the gate in under 1 percent of 4,000 draws. An effect of five
  noise units passes in over 99 percent. A reversed effect never passes. The
  limits were fixed before the run.
- **Flank padding** (`tests/property/test_ipsae_properties.py`, `TRAPS.md`
  T-04). Padding a chain with residues that pass no PAE cutoff leaves ipSAE
  unchanged. Chain labels, residue order and a third chain also leave a chain
  pair unchanged.

Limits:

- The mutants were chosen by the same assistant that wrote the code. A mutant
  that was never thought of is not tested.
- Defects outside this code (gate G3, control provenance, raw-results
  immutability) are not covered here. The statistics-code defect is covered
  when that code exists (V3).
- Pooling across designs cannot be written in this code, and pairing by
  position equals pairing by seed, so those two are not counted.

Moved to V3, because they need the statistics code: shuffled-label null,
decision-rule false-win and detection rates at the registered effect sizes,
and the charge-only baseline (`TRAPS.md` T-02). The positive control with real
labels needs the labelled control panel.

### V3. Falsifiability and power

For each of RH1, RH2, RH3 and RA1:

- State the result that would falsify it, in one sentence, before any run.
- Re-derive the power simulation of A14 section 9 (parameter 4) on the real
  labelled data. It was run under an assumed baseline AUROC of 0.65 and a score
  correlation of 0.5. If power is low, say so and do not run it as a test. A14
  section 8 already expects that only RH1 may reach a decisive result.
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
  sees the code and the data, not the conclusion. A14 section 7 requires review
  by a different AI model family or by a human, so the reviewers are not from
  the family that wrote the code.
- The reviewers are a verification tool outside the study pipeline.
  `PROTOCOL.md` section 14 rejects multi-agent orchestration as part of the
  pipeline. If reviewers ever become part of the released pipeline, that
  section needs an amendment first.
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
| V1 reference check of ipSAE | script and tests written; real run needs the cell 11 files |
| V2 known-answer tests | planned |
| V3 falsifiability and power | planned, needs the statistics code |
| V4 re-audit of cells 12 to 14 | planned |
| V5 provenance and literature | planned |
| Reviewer pass, stage one | planned |
| Reviewer test with planted bugs | later |
