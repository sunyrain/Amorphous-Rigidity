# Density peaks and shear relaxation diagnostics in three-dimensional polydisperse soft spheres at six system sizes

**[Jiangjie Qiu](https://orcid.org/0009-0002-3658-4733) · Tsinghua University · 25 December 2026 · [doi:10.5281/zenodo.25622206](https://doi.org/10.5281/zenodo.25622206)**

OpenAI Codex assisted with the simulation workflow, numerical analysis, verification and writing. See [terms for the data, text and code](LICENSE.txt). The [Zenodo record](https://zenodo.org/records/25622206) contains an analysis ZIP and twelve parts of the time series.

**Finite-size benchmark, version 0.1.0.** The two preparation protocols yield 272 starts across six periodic boxes. Each start has two zero-field, displacement-only continuations. The statistics use a start as the unit of replication. The release covers measured observables and the reduction to tables. See [Methods](METHODS.md) for the potential, timing, definitions and scope.

## Reproduce the numerical results

The small tables require only Python 3. Run these commands from this directory.

```sh
python -B reproduce.py
python -B reproduce.py --all
```

For the optional per-frame check, download all twelve `observables.npz.partNN` files from [Zenodo](https://zenodo.org/records/25622206) into one folder. The [restoration script](join.py) verifies the parts and the assembled file by SHA-256. If you already have the assembled `observables.npz` beside the script, you can skip the first command. The second command requires NumPy.

```sh
python -B join.py /path/to/parts
python -B reproduce.py --raw observables.npz
```

Tested with Python 3.12 and NumPy 1.26.4. The script reads data relative to its own location and writes only to the terminal. The optional archive path is relative to the current working directory. The last check tests 11,424 numerical fields to an absolute tolerance of $2\times10^{-12}$.

## Selected pooled means

| Box side | Particles | Starts | Number peak amplitude | Scaled number intensity |
|---:|---:|---:|---:|---:|
|8|512|48|0.171935|2.445854|
|12|1,728|48|0.101887|2.418549|
|16|4,096|48|0.069463|2.387241|
|20|8,000|48|0.051460|2.366084|
|24|13,824|48|0.040256|2.358726|
|32|32,768|32|0.027342|2.362417|

For $L=32$ the mean axial shear diagnostic falls from 0.763434 to 0.323639 as the lag doubles from 16,384 to 32,768. The diagonal diagnostic falls from 0.856199 to 0.469582. The paired decreases are 0.439795 (0.075080) and 0.386617 (0.120204), with one standard error in parentheses. Pair first within each start. This last contrast was selected after examining the data.

At lag 512 the axial diagnostic is 2.535156, 2.537740 and 2.526175 for sides 8, 16 and 32. These are the only sides in the archived lag table that have that exact lag. Comparing the last row for every size would mix changes in size and observation time.

## Data dictionary

* `starts.csv` has 272 rows keyed by `L,index`. The label `group` is `jitter` for randomized cooling starts and `ordered` for the sublattice starts. The initial condition is the basis for the label. No order at measurement is implied. The columns `peak_num,peak_mark` give five-frame mean maxima in the number and signed-diameter channels. The columns `scaled_num,scaled_mark` give means of the rescaled squared maxima. The columns `B_x,B_y` are time- and branch-averaged instantaneous curvatures in the displacement stage.
* `lags.csv` has 4,896 rows keyed by `L,index,direction,j`. The labels `x,y` mean axial and diagonal shear families, respectively. Each family averages three cyclic planes. The time `t` is $jL^2/8$. The columns `G,C` are the stress-increment diagnostic and the uncentered stress correlation defined in Methods.
* `observables.npz` in the data archive holds three numeric arrays. The int32 `keys` array has shape (272, 2) and gives `L,index`. Float64 `uniform` has shape (272, 2, 513, 12) for start, branch, time index and channel. Columns 0 to 5 hold extensive stresses, and 6 to 11 hold curvature densities, in the order axial planes 12, 23, 31 followed by diagonal planes 12, 23, 31. Float64 `peaks` has shape (272, 5, 2, 4) for start, preparation frame, channel (number, signed diameter), then amplitude and the three integer wave indices. Only the maximizing mode per frame and channel is stored.

## Limits

There is no applied shear in these paths. The increment formula is an equilibrium response identity used here as a diagnostic on finite preparations. Neither equilibrium nor a long-time plateau is certified. A shrinking maximum in one wave-number band does not rule out all Bragg atoms. The archive omits particle coordinates, trial moves and the full Fourier grids. It supports independent analysis of recorded observables, not a rerun of the particle simulation.
