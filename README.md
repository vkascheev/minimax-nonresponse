# Exact minimax risk under dependent nonresponse at all rates

Reproducibility candidate only; not a published or human-peer-reviewed manuscript. It is the corrected extended 18-page manuscript from the 22 December 2026 audit. The source and PDF are preserved byte-for-byte; the numerical research code matches the v3 publication kit. The revised manuscript addresses a too-strong approximation claim and corrects a cross-reference and literature attribution. Its two separately documented publication reviews must still be reconciled at the same source hash before a public release.

This research was initiated and coordinated by Vladislav Kashcheev, and results, proofs and text were developed substantially by AI research agents. Do not claim human mathematical verification, formal Lean verification, peer review or historical priority. See the original low-rate note at https://gist.github.com/vkascheev/81b0db54abb8d22290d2f3d5deea4092 . Proposed preprint destination: an explicitly AI-compatible archive (Diderot mathematics, alphaXiv AI Track, Hexagon subject to its ORCID and source requirements). Preprint category: math.ST. Suggested keywords: finite populations, minimax estimation, dependent nonresponse, missing-data mechanisms, binary totals, linear programming, randomized estimators. Publication license to be selected with approval/confirmed rights. No private research audit, internal role instructions, logs or GitHub contribution records are included.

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

These are computation checks, not human or independent proof certification. The original source was independently reviewed computationally; the final independent agent review is not claimed here. See SHA256SUMS for the preserved artifacts and reproducibility code.
