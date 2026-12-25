# Six directed simple shears for an exact orientation average

**[Jiangjie Qiu](https://orcid.org/0009-0002-3658-4733) · Tsinghua University · 25 December 2026 · [doi:10.5281/zenodo.25627916](https://doi.org/10.5281/zenodo.25627916)**

OpenAI Codex assisted with mathematical arguments, verification code and writing. See [terms for the text and code](LICENSE.txt).

**Version 0.2.0.** The [paper](six-shears.pdf) keeps the calibrated results of [v0.1.0](https://doi.org/10.5281/zenodo.25622186) and adds the unknown-angle analysis in Sections 5–8. Read the [main source](six-shears.tex) and [new proof](offset.tex). No trajectory files are required. Independent review is pending.

## Question

Fix the state and time. A directed query gives one scalar $K(a,n)=Q(D)+\tau:H$, where $a,n$ are orthogonal unit vectors in three dimensions, $D=(an^\top+na^\top)/2$, $H=(nn^\top-aa^\top)/2$, and $Q$ is any quadratic form on symmetric traceless matrices. There is no extra access to the stress $\tau$.

* The mean over all rotations is recovered exactly from **six** directed scalars. In each of the three cyclic coordinate planes rotate both vectors by $\pm\frac12\arcsin\sqrt{2/5}$. Average the six results.
* Five cannot suffice for the whole class. Five would force three vector frames to have incompatible Gram matrices. The proof allows real weights, nonlinear decoding and deterministic adaptation.
* One known normal stress combination reduces the number of shear readings to five. Equation (4) of the note gives the correction.

The lower bound is a worst-case result. It does not establish the dimension of any prescribed cooling ensemble, the cost of estimating a tangent from noisy data, or the existence of a rigid glass phase. The finite rank computation is a supplementary check.

## A common unknown angle

Rotate every ordered pair by the same unknown angle within its own shear plane. A fixed linear combination that works for all angles requires **at least eleven** readings, even with signed weights. Section 6 gives **twelve** equally weighted settings. The general eleven-setting question remains open. The exclusion in Section 7 only treats two positive pentagonal rings and one pole.

[Download the settings](shear-directions.csv). Each row contains the ordered unit vectors a and n and a weight of 1/12. Use the analytic directions in Section 6 when rounding matters. A common rigid rotation in space already preserves the original six-point rule.

The new results include the sharp worst-case bias of the original six, a bound for unequal angle errors and minimax risk for twelve independent Gaussian readout errors of common variance.

## Reproduce

Tested with Python 3.12 and NumPy 1.26.4 and SymPy 1.14.0. In this directory, run

```sh
python -m pip install -r requirements.txt
python -B verify.py
python -B check_shears.py
```

The first script checks the six-point moments, the five-point construction with its stress correction, the coefficients in the Gram identity, and exact ranks 15 and 20 on 125 rational rotations. Supplying different directions to the program is unnecessary. The impossibility proof is on page 3.

The second script checks two exact phase cancellations with SymPy, then forms real numerical response tensors for 1,025 common offsets and 2,048 perturbation trials. It regenerates the settings CSV. The numerical trials are consistency checks.

Compile the editable note with two passes of `pdflatex -no-shell-escape six-shears.tex` in a clean directory. Keep both TeX files in the same directory.

## Scope of the comparison

[Isotropic projection](https://arxiv.org/abs/cond-mat/0509705), [angled shear waves for stress measurement](https://arxiv.org/abs/2008.00776) and [sampling signals on the rotation group](https://arxiv.org/abs/1508.03101) provide related contexts. The result here concerns the exact minimum for the specific measurement class above. No claim of priority or peer review is made.
