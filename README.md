# Activation-energy asymptotics of the two-dimensional manifold equations

Michael D. Walker and Michael E. Mueller, Princeton University

Sources of the paper and the supplementary material, the figures, and the computations behind them.

## Contents

| | |
|---|---|
| `cnf-template.tex` | the paper, in the Combustion and Flame template (`cnf.sty`, `cnf-num.bst`, `elsarticle.cls`) |
| `cnf-supplement.tex` | the supplementary material of the paper |
| `main.tex` | the long version, with the full derivations |
| `walker-cnf-manifold-asymptotics.bib` | the references of all three |
| `CNF_Manifold_Asymptotics.pdf`, `CNF_Manifold_Asymptotics_Supplement.pdf`, `Manifold_Asymptotics.pdf` | the three documents, built from these sources |
| `figures/` | the figures of the three documents. The analysis figures are PDF and 1200 dpi PNG, with their TikZ sources (`Manifold_Asymptotics_*.tex`, built by `make_figures.py`, which also collects them in `Manifold_Asymptotics_Figures.pdf`). The two-dimensional manifold solutions are PDF and 1200 dpi PNG (`PDRs_*`, drawn by `pdrs/tools`). The published figures reproduced in the appendix of `main.tex` are `Mueller_*` and `Novoselov2021_*`, as PNG images and the lossless PDF copies that `main.tex` includes. |
| `numerics/` | recomputes the data of the analysis figures and the computed numbers in the documents (`numerics/README.md`) |
| `pdrs/` | the two-dimensional manifold solutions, with the patched `PDRs` release, the scripts that drive and analyze the computations (`tools/`), the tables (`results/`), and what they show (`RESULTS.md`). `pdrs/README.md` explains how to rebuild them. |

## Building

Each document is built with pdflatex, bibtex, and then pdflatex twice, for example

```
pdflatex cnf-template && bibtex cnf-template && pdflatex cnf-template && pdflatex cnf-template
```

and the same for `cnf-supplement` and `main`.

| | command | needs |
|---|---|---|
| figures | `python figures/make_figures.py` | a LaTeX installation with pgfplots; Ghostscript to crop (optional) |
| numbers | `python numerics/run_all.py` | Python 3.8+ and NumPy |
| two-dimensional solutions | see `pdrs/README.md` | gfortran, SUNDIALS 4.1.0, Python with NumPy, SciPy, Matplotlib, and Cantera |

The run directories of the two-dimensional solutions (`pdrs/run_archives/`, 222 MB) are not in this repository.
