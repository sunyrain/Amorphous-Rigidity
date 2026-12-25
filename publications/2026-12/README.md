# Structural information and shear in disordered solids

**[Jiangjie Qiu](https://orcid.org/0009-0002-3658-4733) · Tsinghua University · 25 December 2026 · shears v0.2.0 · network and data v0.1.0**

Three independent research packages are collected here. Their hypotheses and measurement protocols differ. Each can be checked from its own directory.

### Cite the relevant result

* [Network bounds · research report](https://doi.org/10.5281/zenodo.25622199)
* [Six directed shears · preprint v0.2.0](https://doi.org/10.5281/zenodo.25627916) · [original v0.1.0](https://doi.org/10.5281/zenodo.25622186)
* [Six sizes · data archive including the time series](https://doi.org/10.5281/zenodo.25622206)

| Directory | Question | Scope |
|---|---|---|
|[network-bounds](network-bounds/README.md)|How much can exact finite-order structural statistics miss?|Three-dimensional spring networks. Chinese proofs and finite checks with an English introduction.|
|[six-shears](six-shears/README.md)|How many scalar shear directions determine a rotational mean?|Six calibrated readings are optimal. With a common in-plane offset, a fixed linear rule needs eleven or twelve. English proof, checks and coordinates.|
|[soft-sphere-benchmark](soft-sphere-benchmark/README.md)|How do measured peaks and stress fluctuations change with size and lag?|Six finite particle counts and 272 preparations. The optional measured time series are part of the separate data archive.|

The network models have prescribed reference positions and bonding rules. The measured particle trajectories use a nonadditive repulsive potential at positive temperature. No implication from the network theorems to the existence of a low-temperature equilibrium glass in the particle model is claimed.

The earlier network construction was made public in [Amorphous-Rigidity](https://github.com/sunyrain/Amorphous-Rigidity/tree/0f57950bad66f2fda295ae905effbfd204c46819). The present collection identifies those files in the network package. Each package is a research draft pending external review.

Original texts and data in this collection are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original Python programs in these three packages use the MIT license, with the terms in each package. These permissions are limited to the collection. OpenAI Codex assisted with the research, computational checks, writing and preparation of the archives.
