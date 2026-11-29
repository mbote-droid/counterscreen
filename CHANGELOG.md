# Changelog

All notable changes to this project are recorded here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/). `BUILD_JOURNAL.md`
remains the record of defects and their diagnoses; `FINDINGS.md` records
measurements that changed a decision.

Dates are 2026. History before this file existed is reconstructed from the
git log and `PREREGISTRATION.md` amendments.

## [Unreleased]

### Added
- `CHANGELOG.md` (this file).
- `SETUP.md` restored. It had been removed while 28 references to it remained.

### Changed
- `boltz` added to the mypy missing-imports list, because it is installed only
  in the notebook environment and never in the project's own environment.

### Fixed
- Formatting of `scripts/kaggle/cell1_resolve.py`, which failed `make lint`.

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
- Day-1 Kaggle cells as runnable files in `scripts/kaggle/` (5 Nov).
- Snakefile, CI workflow, Dockerfile, claim checker.

### Changed
- G8 moved to the front of the gate cascade (A10).
- Specification file `CLAUDE.md` renamed `PROTOCOL.md`.

### Fixed
- G0 chain-break, clash, chirality and bond-geometry rules (F-9, F-11, F-12,
  F-21).
- Sequence extraction across unmodelled gaps (ISSUE-028).
