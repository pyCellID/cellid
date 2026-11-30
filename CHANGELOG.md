# Changelog

All notable changes to cellid. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and versions follow the policy in
`CONTRIBUTING.md` ("Versions and releases"): what decides the version number is whether
**Cell-ID's results** change.

Every release states its **Results** status: whether `out_all` and the other outputs can
differ from the previous release for the same inputs and parameters.

## [Unreleased]

Preparing the first release, **1.5.0**.

**Results:** identical to Cell-ID 1.5.0 as distributed with rcell2
(`rcell2-cellid`, commit `93e7f09`). The C code in `src/` has not changed; only comments
were added (checked by `make check-unchanged`).

### Added

- Build with `make`, always with `-ffp-contract=off` so results are identical on every
  platform (C81); continuous integration on GitHub Actions.
- Test suite (pytest) that runs the `cell` executable from the outside: synthetic images
  with known ground truth, real time-course images, golden references of `out_all`,
  known bugs as `xfail` tests, and the effect of the main parameters.
- Coverage of `src/` (gcovr) shown on every CI run; tests under AddressSanitizer and
  UndefinedBehaviorSanitizer.
- Behaviour catalogue (`docs/behavior.md`): known bugs (B), characterized behaviour (C),
  parameters (P), open questions (Q) and proposed improvements (M), each with its evidence.
- Documentation site (https://cellid.readthedocs.io): user guide, developer guide, C
  reference from the Doxygen comments and the full Doxygen manual.
- Doxygen comments for the functions of the pipeline (39 of 103 functions), with their
  catalogue entries and known bugs; unused functions are marked as such.
- Tutorial (from images to a first analysis) with build instructions for Linux, macOS
  (Homebrew) and Windows (WSL or MSYS2); CI jobs on macOS and Windows.
- Nucleus example (`tests/data/nucleus`: bright field, a histone marker and two other
  channels) with tests that validate the nucleus on real images, and a user guide page on
  measuring the nucleus.
- Benchmarks of time and peak memory (`make bench`), shown on every CI run.
- C exercises for learning (`ejercicios/`), formatting rules (`.clang-format`),
  `CONTRIBUTING.md`, `CITATION.cff`.
