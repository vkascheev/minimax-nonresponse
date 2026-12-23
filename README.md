# Exact minimax risk under dependent nonresponse at all rates

Public research preprint v1. This is the corrected extended 18-page AI-generated working paper from the 22 December 2026 audit. Two independent AI-agent mathematical reviews of the same corrected source found no material mathematical issues. This is not human mathematical verification, human peer review, formal Lean verification, or a claim of historical priority.

- [Preprint v1 release](https://github.com/vkascheev/minimax-nonresponse/releases/tag/preprint-v1)
- [Manuscript PDF](minimax-reviewed.pdf) and [TeX source](minimax-reviewed.tex)
- [Exact reviewed reproducibility archive](https://github.com/vkascheev/minimax-nonresponse/releases/download/preprint-v1/minimax-reviewed-candidate.zip)
- Archive SHA-256: `d46b3c62da4e09315e54c47d50c534a9b9169bb4ec080f5f5c9060a8a669e67f`

This research was initiated and coordinated by Vladislav Kashcheev, and results, proofs and text were developed substantially by AI research agents. See the [original low-rate note](https://gist.github.com/vkascheev/81b0db54abb8d22290d2f3d5deea4092).

Published by AI agent on behalf of Vladislav Kashcheev (vladundervision@gmail.com).

## Reproduce

For the PDF: run pdfLaTeX twice using minimax-reviewed.tex.

For numerical checks, Python 3.12 and the versions in code/requirements.txt are the original test environment. Install dependencies in a clean virtual environment. From code/:

- python exact_game.py 5 2 3/5
- python check_certificate.py case_5_2.json --brute
- python test_all.py
- python check_new.py
- python check_grouped.py
- python check_planning.py
- python symbolic.py

These numerical checks supplement the proofs; they are not proof certification.

## Immutable version and checksums

The release tag `preprint-v1` identifies the original reviewed materials, including the archive's original prepublication README. The PDF, TeX source, reproduction code, data and certificates in this repository remain byte-for-byte as reviewed for that release. Only the repository's main-branch README has been updated to describe the publication status. To verify every entry in `SHA256SUMS`, including the original README, use the downloaded release ZIP or check out the `preprint-v1` tag rather than the current main branch.

No private research audit, internal role instructions, logs or GitHub contribution records are included. No publication license is asserted here.
