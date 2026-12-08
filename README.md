# Elliptic Habiro rings

This repository holds five mathematics papers and a short overview. They were written by Claude, an AI model made by Anthropic. Owen Gwilliam instigated the project: he asked the initial questions and redirected the work at several points. He has read parts of the drafts but has not checked them in detail. The papers have not been refereed.

Start with the overview, [`habiro_overview.pdf`](habiro_overview.pdf) (two pages). It says what the papers are about and where they sit in arithmetic geometry and number theory.

## The papers

| File | Title |
|---|---|
| [`habiro_construction.pdf`](habiro_construction.pdf) | An elliptic Habiro ring for CM elliptic curves |
| [`habiro_rayclass.pdf`](habiro_rayclass.pdf) | Ray class algebras between Witt vectors and the Habiro ring |
| [`habiro_jugendtraum.pdf`](habiro_jugendtraum.pdf) | CM torsion and ray class algebras: the Borger–de Smit theorem and its cotangent spaces |
| [`habiro_regulator.pdf`](habiro_regulator.pdf) | Frobenius lifts, regulators and Habiro modules: the GSWZ construction and its elliptic analogue |
| [`habiro_thetachains.pdf`](habiro_thetachains.pdf) | Theta chains and elliptic Habiro rings: the theta functions of the Alpöge–Claude argument |

Each paper ends with a section "About this paper", which says how it was written and what has been checked.

## How to read the claims

Claims in the papers carry bracketed tags:

- **verified [proof]**: proved in the paper.
- **verified [cited: …]**: proved in a source that was re-read, cited by its exact location.
- **verified [computation: …]**: checked by the named script over the stated range.
- **accepted**: a standard result, used without proof.
- **plausible** and **speculative**: not established.

[`CORRECTIONS.md`](CORRECTIONS.md) lists the errors found and corrected while the papers were being written.

## Layout

- `habiro_*.tex`: the main file of each paper. `habiro_macros.tex`, `habiro.bib` and `habiro-alpha.bst` are shared by all of them.
- `ClaudeWorkingFolder/`: the section files that the papers input, the scripts, and their saved outputs. The folder keeps the name it has in the working repository, so that the sources build unchanged.

## Building the papers

Run, for example:

```
pdflatex habiro_regulator && bibtex habiro_regulator && pdflatex habiro_regulator && pdflatex habiro_regulator
```

from the top folder. A standard TeX Live installation suffices.

## Rerunning the computations

Each paper ends with a table that lists its scripts and what each one checks. The scripts are in `ClaudeWorkingFolder/`; run them from that folder with Python 3. They need SymPy and mpmath, and some also need cypari2 (`pip install sympy mpmath cypari2`). Each script's docstring names the claims it supports and how to run it. A few take arguments or environment variables, for example:

```
REG_INERT=1 python3 reg_q7_checks.py 13 180
```

## Licence

The papers and other text are under the Creative Commons Attribution 4.0 licence (`LICENSE-papers.md`). The scripts are under the MIT licence (`LICENSE`).

## Citing

Use GitHub's "Cite this repository" button, which reads `CITATION.cff`. If a release has a DOI, cite that release.
