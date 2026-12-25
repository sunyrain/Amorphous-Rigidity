# Methods and provenance

## System

There are $N=L^3$ mobile particles in a periodic cube, with density 1. Length and energy are in reduced units and $k_B=1$. The deterministic quantiles for $j=0,\ldots,N-1$ are

$$
u_j=(j+1/2)/N,\qquad d_j=\frac{29/40}{\sqrt{1-(1-0.45^2)u_j}} .
$$

Use the minimum-image separation $r$, contact length $s_{ij}=(d_i+d_j)(1-|d_i-d_j|/5)/2$, $q=|r|^2/s_{ij}^2$, and $c=25/16$. For $0<q<c$ the pair energy is

$$
f(q)=q^{-6}-28c^{-6}+48c^{-7}q-21c^{-8}q^2 .
$$

It vanishes for $q\ge c$. The inverse-power soft-sphere family and swap strategy have precedents in [Ninarello, Berthier and Coslovich, Phys. Rev. X 7, 021039 (2017)](https://doi.org/10.1103/PhysRevX.7.021039). This benchmark fixes a quantile list and its own finite preparation schedules.

## Sampling

Each size uses equal numbers of two initializations. Begin at unit-cell centers.

1. For `jitter` shift each coordinate uniformly by up to 0.26, permute diameters uniformly, run at $T=0.8$ for 1,024 and cool geometrically to 0.12 in 16 intervals of 128.
2. For `ordered` shift each coordinate uniformly by up to 0.035. Place the smaller half of the diameters on odd-parity cells, the larger half on even-parity cells, randomizing each half. Run directly at $T=0.12$ for 3,072.

Wait 32,768 at 0.12 in both groups, then record the state and 64 more frames at intervals of 1,024. These times count attempted updates per particle in expectation. Each segment uses a Poisson number of attempts. Proposal types are displacement with probability 0.8 and diameter exchange with probability 0.2, with Metropolis acceptance. The exchange proposal chooses one of four partitions uniformly, using spatial cells of side 4 with offset 0 or $(2,2,2)$ and diameter bins of width 0.1 with offset 0 or 0.05. Given a uniform first slot, choose another uniformly in its cell and bin or make a null attempt.

The final frame starts two independent continuations conditional on that frame. These run at $T=0.12$ without diameter exchanges or applied loads, with Poisson attempt rate one per particle. All position proposals use independent uniform displacements in $[-0.075,0.075]^3$. For the archived uniform records, $t_m=mL^2/8$ for $0\le m\le512$. Time in the two stages has different dynamical meaning. Exploratory pilot samples are excluded.

## Density

At preparation frames 0, 16, 32, 48 and 64 and for $k=2\pi j/L$ with $j\in\mathbb Z^3$, the frame maximum and scaled squared value are

$$
M=\max_{1\le |k|\le12}\frac1N\left|\sum_i w_i e^{\mathrm i k\cdot x_i}\right|,
\qquad D=\frac{N}{\log N}M^2 .
$$

Weights are all one, or +1 for the larger half and -1 for the smaller half of diameters. The mode search was numerical, with the winning amplitudes re-evaluated by direct phase summation. Average $M$ and $D$ separately across the five frames. The wave index is allowed to change between frames. The archived maxima support this reduction but do not permit an independent search over all Fourier modes.

## Shear diagnostics

For a bond of unit direction $v$ and a cyclic plane $(k,l)$, set $m_x=v_kv_l$ and $m_y=(v_k^2-v_l^2)/2$. The second family is rotated through 45 degrees. For each active bond let $w=-2qf'(q)$ and $a=4q^2 f''(q)$. The extensive stress and the curvature density averaged over the two shear orders are

$$
S_d=-\sum w m_d,\qquad
b_d=\frac1N\sum\left[a m_d^2-\frac{w}{2}(v_k^2+v_l^2)\right].
$$

For each start and direction, $B_d$ averages $b_d$ over the two branches, all 513 frames and the three cyclic planes. The averages below weight both branches equally, and use the three planes and all $513-j$ valid pairs per branch at lag $t=jL^2/8$.

$$
\widehat G_d(t)=B_d-\frac{\langle(S_d(m+j)-S_d(m))^2\rangle}{2NT},\qquad
C_d(t)=\frac{\langle S_d(m+j)S_d(m)\rangle}{NT}.
$$

Never form a pair between branches. The stress increment method has an equilibrium basis in [Wittmer, Xu and Baschnagel](https://arxiv.org/abs/1510.01475). These finite-duration preparations have no certificate of equilibration. The outputs are fluctuation diagnostics. No independent loading experiment is in this dataset.

The pooled standard error is the sample standard deviation of one scalar per start divided by the square root of the number of starts. It describes between-start scatter under the chosen preparations. It does not account for equilibration, size or time bias. The `--all` switch separates the two preparations as a sensitivity check.

## Extract and limitations

This is a derived numerical dataset. The archive includes 544 paths of recorded uniform stress and curvature, five peak records per start and channel, and two smaller reference tables. Wave fields, coordinates, sampling code, rejected moves and other project measurements are outside the release. No literature datasets are included.

At extraction the 544 source path files were compared with their recorded SHA-256 values and the sampling grids and absence of exchanges were checked. The three source-table digests, in extraction order, are

```text
e8af2bd3fd3eb09e9a74e09921977a75ea60c377b4ef25d96207512a79fa08ec  formal_summary/seeds.csv
64607184bb9843afaaed2ccdcb74acd4951a8cfb099c23db9db4abc4db6d1926  physical/summary/lag_seeds.csv
1933d5e828c63770107df6bf950669020b4efb00b2e4af024088d1c1978335b9  physical/summary/seeds.csv
```

The historical simulation manifest originally keyed two different files by the same basename, `structure_movable.py`. The test-file digest was retained and the runtime module digest was recorded retrospectively during the run as `83f8dbc5e7eca5932a1c41f4280e9733183fef6dbfe315257fd9657669c07256`. The source-table hashes and the checks on this extract should not be read as a complete pre-run registration.
