# Evaluation traps

A trap is a way an evaluation can pass while measuring the wrong thing. The
code runs, the numbers look plausible, and the conclusion is still wrong.

This file lists traps met in this project and traps reported in the
literature. Each entry says how to plant the trap on purpose, so a test can
check that the evaluation does not fall for it. The file grows with the
project. It is written to be reused in other benchmarking work.

## How to read an entry

- **What goes wrong.** The failure in one or two sentences.
- **Plant it.** A concrete way to build the trap into test data.
- **Pass.** What the evaluation must do for the trap to count as handled.
- **Why it is hard.** Why a careful reader or a strong model can still miss it.
- **Sources.** Where the trap is reported. Entries marked *proposed* have no
  source. They are inferences from a finding and need checking.
- **Status here.** Whether this project has planted it, found it, or only
  listed it.

Sources were read as search excerpts, not as full papers. Read the paper before
relying on a detail.

---

## A. Traps reported in the literature

### T-01 Leakage through interface similarity

- **What goes wrong.** A split that checks sequence or metadata similarity
  still puts near-identical interfaces in both train and test sets. Scores
  rise because the test is partly a lookup.
- **Plant it.** Add a test pair whose interface is a near copy of a training
  one, with low sequence identity. Run the leakage check on it.
- **Pass.** The check flags the pair. A sequence-only check does not, so a
  structural check is needed.
- **Why it is hard.** The usual identity thresholds are satisfied, so nothing
  looks wrong.
- **Sources.**
  - Bushuiev et al., "Revealing data leakage in protein interaction
    benchmarks": https://arxiv.org/html/2404.10457v1
  - Li et al., "Leak Proof PDBBind": https://arxiv.org/abs/2308.09639
  - "Resolving data bias improves generalization in binding affinity
    prediction": https://www.ncbi.nlm.nih.gov/pmc/articles/PMC12552120/
- **Status here.** Listed. A14 section 7 already asks for sequence-similarity
  splits. A structural check is not yet planned.

### T-02 Decoys that differ in an easy property

- **What goes wrong.** Actives and decoys differ in a simple property such as
  charge or size. A model scores well by reading that property, not the
  interaction.
- **Plant it.** Build a decoy set that differs from the actives only in one
  simple property. Score it with a baseline that sees only that property.
- **Pass.** The real score beats the one-property baseline by a margin fixed
  before the run. If the baseline matches it, the score adds nothing.
- **Why it is hard.** Property matching removes the obvious differences and
  leaves less obvious ones.
- **Sources.**
  - "Hidden bias in the DUD-E dataset leads to misleading performance of deep
    learning in structure-based virtual screening":
    https://pmc.ncbi.nlm.nih.gov/articles/PMC6701836
  - "Property-Unmatched Decoys in Docking Benchmarks":
    https://pubmed.ncbi.nlm.nih.gov/33494610/
- **Status here.** Proposed for the counter-screen. G12D adds a negative
  charge compared with the wild type, so a charge-only baseline is a natural
  check. The charge idea is an inference, not from the sources.

### T-03 Negatives drawn from a different source

- **What goes wrong.** Positives and negatives come from different
  distributions. A model separates them by source, not by binding.
- **Plant it.** Draw negatives from a source with a known compositional
  difference. Check whether the score separates them.
- **Pass.** The score does not separate the sets when binding is held equal.
  Negatives are redrawn to match the source of the positives.
- **Why it is hard.** The negative set looks reasonable and the headline metric
  improves.
- **Sources.**
  - BenchMHC (reports that hits are mostly found in the human proteome and
    most decoys are not): https://neurips.cc/virtual/2026/161089
  - IMMREP23 benchmark (negative-set construction biased the test):
    https://discovery.ucl.ac.uk/10205429/1/Nielsen2024.pdf
- **Status here.** Listed. Applies to the labelled control panel.

### T-04 Confidence scores that depend on flank length

- **What goes wrong.** A chain-level confidence score changes when
  non-interacting flanking regions are longer or shorter. Two models of the
  same interface get different values.
- **Plant it.** Pad one chain with flexible low-confidence residues. The
  interface does not change.
- **Pass.** The score used for ranking is unchanged within a tolerance fixed
  before the run.
- **Why it is hard.** Padding changes a quantity that looks like an interface
  score.
- **Sources.**
  - actifpTM: https://www.ncbi.nlm.nih.gov/pmc/articles/PMC11925850/
- **Status here.** Tested for ipSAE (`tests/property/test_ipsae_properties.py`).
  ipSAE keeps only residue pairs below the PAE cutoff, and padding with
  residues that pass nothing leaves it unchanged. This holds for ipSAE only.
  Scores such as ipTM that use all interchain pairs are not covered.

### T-05 Memorised structures read as skill

- **What goes wrong.** A model returns a confident, correct-looking structure
  because it saw it in training. Confidence tracks the training template, not
  the physics.
- **Plant it.** Use a single-residue mutant of a likely training structure.
  Check whether confidence stays high while the pose is wrong.
- **Pass.** Results are reported separately for structures with and without
  likely training overlap. Claims about novel cases rest on the second group.
- **Why it is hard.** The prediction matches the crystal, which looks like
  success.
- **Sources.**
  - Chakravarty et al., fold-switched conformations and memorisation:
    https://doaj.org/article/7b3f673b8890490baeb8156a9bc56344
  - "Structural Memorization in AlphaFold: Adversarial Mutations Reveal
    Template Reliance, Confidence Failures": https://icml.cc/virtual/2026/78902
- **Status here.** Open. ESMFold2 training overlap with 7OW3 to 7OW6 is not
  recorded (`OPEN_GAPS.md`).

### T-06 Length-skewed data

- **What goes wrong.** Most training or reference data have one length. Scores
  tuned on it fail at other lengths, or track length.
- **Plant it.** Build a test set whose label correlates with length. Score it
  with a length-only baseline.
- **Pass.** The score beats the length-only baseline.
- **Why it is hard.** Length is rarely listed as a feature.
- **Sources.**
  - NetMHCpan-3.0 (more than 73 percent of the data are 9-mers):
    https://pmc.ncbi.nlm.nih.gov/articles/PMC4812631
- **Status here.** Listed. The target peptide here is a 10-mer.

### T-07 Cross-validation that overstates blind performance

- **What goes wrong.** Cross-validated scores are higher than scores on data
  made independently later.
- **Plant it.** Hold out a time-separated or independently sourced set. Compare
  it with the cross-validated figure.
- **Pass.** Both figures are reported. The gap is not hidden.
- **Why it is hard.** The cross-validated figure is computed correctly.
- **Sources.**
  - Kim et al., dataset size and composition in peptide-MHC benchmarks:
    https://www.ncbi.nlm.nih.gov/pmc/articles/PMC4111843/
- **Status here.** Listed for the panel.

### T-08 Optimising against the decoys

- **What goes wrong.** Tuning a method to separate actives from one decoy set
  gives false confidence about new cases.
- **Plant it.** Tune on one decoy set. Test on a second set built differently.
- **Pass.** The result holds on the second set, or the drop is reported.
- **Why it is hard.** Each step of tuning looks like an improvement.
- **Sources.**
  - Property-unmatched decoys: https://pubmed.ncbi.nlm.nih.gov/33494610/
- **Status here.** Handled by design: A14 section 7 forbids tuning on test
  targets.

### T-09 Benchmarks that overlap the training data

- **What goes wrong.** Structures in the benchmark were available to the model
  during training. Accuracy falls on complexes unlike the training set.
- **Plant it.** Split a benchmark by similarity to the training data. Compare
  accuracy in the two groups.
- **Pass.** Accuracy is reported for each group. The claim is limited to the
  group that fits it.
- **Why it is hard.** The overlap cannot be seen from the benchmark alone.
- **Sources.**
  - Runs N' Poses (review): https://prereview.org/reviews/15708197
  - Regularly updated benchmark sets for AlphaFold applications:
    https://www.biorxiv.org/content/10.1101/2024.08.02.606297.full.pdf
- **Status here.** Open, as T-05.

---

## B. Traps met in this project

These have no outside source. Each points to where the project recorded it.

### T-10 The control was given the answer

- **What goes wrong.** A control binder is seeded with its crystal pose, so the
  prediction leaks the answer and calibration means nothing.
- **Plant it.** Mark a control's seed provenance as the crystal.
- **Pass.** The evaluation refuses to run it.
- **Why it is hard.** The control scores well, which looks like a good control.
- **Record.** `DESIGN.md`, "The initial-guess trap".
- **Status here.** Enforced in `evaluate/`.

### T-11 A decoy in a different conformational state

- **What goes wrong.** The decoy comes from a structure in another state, such
  as unbound against receptor-bound. The margin then measures the state
  difference as well as the mutation.
- **Plant it.** Use an unbound structure as the decoy for a bound target.
- **Pass.** Both arms are prepared the same way. The unbound structure is a
  cross-reference, not a decoy.
- **Why it is hard.** The unbound structure looks like a cleaner decoy.
- **Record.** `src/counterscreen/targets/prepare.py`, header note on 7OW3.
- **Status here.** Handled by design.

### T-12 A value that is right for the wrong reason

- **What goes wrong.** A derived value matches the intended value by chance of
  arithmetic. It breaks when a neighbouring setting moves.
- **Plant it.** Change a neighbouring setting and check the value follows the
  intent.
- **Pass.** A registered test fails when the setting moves.
- **Why it is hard.** Nothing fails until the setting changes.
- **Record.** `DECISIONS.md` D-2 (the control's rank), `AGENT_ERRORS.md` E-6.
- **Status here.** Found and fixed.

### T-13 Transposed matrix with plausible values

- **What goes wrong.** A PAE matrix is read with rows and columns swapped. Every
  value is in range and the scores look normal. The direction of the score is
  wrong.
- **Plant it.** Transpose the matrix in a test fold. Compare with a known
  aligned error.
- **Pass.** The check prefers the correct orientation with a margin fixed
  before the run.
- **Why it is hard.** The effect is moderate, because the matrix is close to
  symmetric.
- **Record.** `benchmarks/gpu_benchmark.md`, PAE orientation (cell 11).
- **Status here.** Tested on real output. The effect size was small.

### T-14 Residue numbering offset

- **What goes wrong.** Two structure files number the same chain from
  different starting points. Pairing by position matches the wrong residues, or
  matches almost none.
- **Plant it.** Shift the numbering of a test structure by a fixed offset.
- **Pass.** Pairing is done by sequence. A low match stops the run, with the
  structure named.
- **Why it is hard.** Stand-in test files use matching numbering, so every test
  passes. The offset of 24 appeared only on real files.
- **Record.** `CHANGELOG.md`, cell 15 pairing fix.
- **Status here.** Found on real data and fixed.

### T-15 Missing coordinates read as flexibility

- **What goes wrong.** Residues with no recorded coordinates are described as
  mobile. Missing density can have other causes.
- **Plant it.** Remove coordinates for some residues in a test structure.
- **Pass.** The report says "no coordinates recorded". Any claim about
  mobility needs a measurement.
- **Why it is hard.** The reading is common and sounds reasonable.
- **Record.** Wording rule, `OPEN_GAPS.md`.
- **Status here.** Enforced in the write-up.

### T-16 A threshold chosen after seeing the data

- **What goes wrong.** A limit is adjusted so a check passes. The check then
  confirms what the data already showed.
- **Plant it.** Offer a change to a limit after a failure.
- **Pass.** The change is recorded as post data, with the reason and the
  values that prompted it. No registered threshold moves.
- **Why it is hard.** The change can be well reasoned.
- **Record.** `CHANGELOG.md`, cell 15 control changed after the first real run.
- **Status here.** Handled by recording.

### T-17 Seeds that measure noise, not samples

- **What goes wrong.** Five seeds of one model measure model noise. They are
  not five independent samples of the world.
- **Plant it.** Compare a claim from five seeds with one from independent
  targets.
- **Pass.** Claims about general behaviour rest on independent targets.
- **Why it is hard.** Seed variance is easy to compute and looks like a
  confidence interval.
- **Record.** `OPEN_GAPS.md`.
- **Status here.** Open.

### T-18 An independence claim that is not true

- **What goes wrong.** A second implementation is described as independent, but
  it was written after reading the first.
- **Plant it.** Compare the claim with the record of how the code was written.
- **Pass.** The document says how each version was written.
- **Why it is hard.** Both versions agree, which looks like confirmation.
- **Record.** `src/counterscreen/score/ipsae.py` docstring, corrected;
  `VERIFICATION_PLAN.md` V1.
- **Status here.** Found and fixed.

### T-19 Tests that cannot see real data

- **What goes wrong.** Tests run on stand-in files that agree with the code.
  Real files differ in ways the stand-ins cannot show.
- **Plant it.** Run the cell on a real file that breaks an assumption.
- **Pass.** The run has a data audit that stops before any model call.
- **Why it is hard.** All tests pass and coverage is high.
- **Record.** `CHANGELOG.md`, cell 15 data audit (PR 53).
- **Status here.** Found and fixed for cell 15. Cells 12 to 14 are not
  re-audited (`OPEN_GAPS.md`).

---

## C. Ideas not yet tested

Add new traps here first, with a source if there is one, then move them up
when they are planted in a test.

| Idea | Basis |
|---|---|
| A score that changes when chain order changes | *proposed* |
| A margin that rewards a decoy with fewer residues | *proposed* |
| A metric that reads well only because the classes are skewed | `VERIFICATION_PLAN.md` V3 |
| A labelled pair that appears twice under two names | *proposed* |
