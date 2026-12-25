# Six directed simple shears for an exact orientation average

**[Jiangjie Qiu](https://orcid.org/0009-0002-3658-4733) · Tsinghua University · 25 December 2026 · [doi:10.5281/zenodo.25622186](https://doi.org/10.5281/zenodo.25622186)**

OpenAI Codex assisted with mathematical arguments, verification code and writing. See [terms for the text and code](LICENSE.txt).

A short mathematical research draft, version 0.1.0. The source and proof are in [six-shears.tex](six-shears.tex). The verification program uses exact arithmetic. No trajectory files are required.

## Question

Fix the state and time. A directed query gives one scalar $K(a,n)=Q(D)+\tau:H$, where $a,n$ are orthogonal unit vectors in three dimensions, $D=(an^\top+na^\top)/2$, $H=(nn^\top-aa^\top)/2$, and $Q$ is any quadratic form on symmetric traceless matrices. There is no extra access to the stress $\tau$.

* The mean over all rotations is recovered exactly from **six** directed scalars. In each of the three cyclic coordinate planes rotate both vectors by $\pm\frac12\arcsin\sqrt{2/5}$. Average the six results.
* Five cannot suffice for the whole class. Five would force three vector frames to have incompatible Gram matrices. The proof allows real weights, nonlinear decoding and deterministic adaptation.
* One known normal stress combination reduces the number of shear readings to five. Equation (4) of the note gives the correction.

The lower bound is a worst-case result. It does not establish the dimension of any prescribed cooling ensemble, the cost of estimating a tangent from noisy data, or the existence of a rigid glass phase. The finite rank computation is a supplementary check.

## Reproduce

Tested with Python 3.12 and SymPy 1.14.0. In this directory, run

```sh
python -m pip install -r requirements.txt
python -B verify.py
```

The output confirms the six-point moments, the five-point construction with its stress correction, the coefficients in the Gram identity, and exact ranks 15 and 20 on 125 rational rotations. Supplying different directions to the program is unnecessary. The impossibility proof is on page 3.

Compile the editable note with two passes of `pdflatex -no-shell-escape six-shears.tex` in a clean directory. The archive PDF uses the same mathematical body with a separate running header and page numbers.

## Scope of the comparison

[Isotropic projection](https://arxiv.org/abs/cond-mat/0509705), [angled shear waves for stress measurement](https://arxiv.org/abs/2008.00776) and [sampling signals on the rotation group](https://arxiv.org/abs/1508.03101) provide related contexts. The result here concerns the exact minimum for the specific measurement class above. No claim of priority or peer review is made.
