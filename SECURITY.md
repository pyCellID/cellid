# Security policy

## Supported versions

Security fixes go to the latest release of cellid (today the 1.5 series). Older releases
are not patched: update to the latest one.

## What to report

Cell-ID reads images, a parameters file and lists of images given by its user. A report is
welcome when an input file, valid or not, makes Cell-ID:

- write or read outside the memory reserved for it, or use memory already freed (a crash,
  or a report from AddressSanitizer);
- run code, or read or write files other than those it was asked to;
- give results silently corrupted by the input instead of stopping with an error.

Ordinary bugs (wrong results on valid inputs, crashes without memory corruption, unclear
errors) are better reported as public issues.

## How to report

Please **do not open a public issue** for a vulnerability. Use GitHub's private reporting
for this repository: the **Security** tab, then **Report a vulnerability**. Include the
version of Cell-ID (`cell -h`), the command, and the smallest input files that show the
problem.

Cell-ID is maintained by volunteers: we will answer as soon as we can, agree with you on
a fix and on when to publish it, and credit you in the changelog unless you prefer not.

## How the code is checked

The test suite runs in CI with AddressSanitizer and UndefinedBehaviorSanitizer
(`make sanitize`). The plan for making the C code safer, module by module, is in the
"Security" section of `docs/developer/reorganization.md`.
