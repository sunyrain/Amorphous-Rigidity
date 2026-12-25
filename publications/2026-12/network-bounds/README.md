# Sharp limits of predicting relaxed shear from finite structural statistics in three-dimensional spring networks

**[Jiangjie Qiu](https://orcid.org/0009-0002-3658-4733) · Tsinghua University · 25 December 2026 · [doi:10.5281/zenodo.25622199](https://doi.org/10.5281/zenodo.25622199)**

OpenAI Codex assisted with mathematical arguments, computational checks and writing. See [terms for the text and code](LICENSE.txt).

**Research draft · 0.1.0 · English overview and Chinese proofs**

Consider two-species, three-dimensional central-force networks with distance cutoffs and unit springs. Can one recover the relaxed shear modulus from a fixed finite hierarchy of exact structural observations? This archive separates the question of identifiability from statistical noise.

## Strongest claim in this draft

Fix the correlation order, the cutoff on ring length, and the number and radius of observed balls. Their locations are unrestricted. The observer may know the full joint law of such windows, the unmarked point-process law, the affine tensor, rank density and other local statistics specified in [Theorem SM](research/SMOOTH_SHEAR.md). Use affine boundary layers in growing physical cubes. Normalize the energy as twice the relaxed energy per volume. Fix the affine simple-shear modulus $B=8/9$ and require every symmetric strain of unit Frobenius norm to have stiffness at least $0<g\le 3/4$.

The draft constructs structures with common observations that realize **every value in any prescribed closed subinterval** of $(g/2,8/9)$. Within this model class, the resulting minimax absolute error for a point estimate is

$$
\frac{1}{2}\left(\frac89-\frac g2\right).
$$

The upper bound follows by taking the midpoint of the admissible interval. For the lower bound choose a pair arbitrarily close to its ends. The observation law can depend on the subinterval and on the requested measurement limits. No claim is made that every measured dataset has this much ambiguity.

The construction allows anisotropy and a structural scale that grows with the requested observations. It uses mixing, smoothly perturbed reference positions and prescribed interaction rules. Its relaxed modulus is a static spring-network quantity. Extending this result to equilibrated, freely moving particles at positive temperature requires a separate argument.

## 阅读次序与版本

1. [定理 SM](research/SMOOTH_SHEAR.md) 是本选编重点。在固定距离截断与单位弹簧下，把连续位置扰动、平移混合和最坏误差放在同一个问题里。
2. [有限观测短证](SHEAR_LIMITS.md) 给出矩匹配、卸载试场与低频条件。收录原第 1 至 5 节、附录 A 与相关复算说明，删去另外两段锗硒应用。它与 SM 的刚度规则不同，不能将两篇中的常数互换。
3. [问题定义](DEFINITIONS.md)、[原三层分离](PROOFS.md)及[原参考文献](research/proof-references.md)与三份历史检查文件保留了首次公开版本。[原始提交](https://github.com/sunyrain/Amorphous-Rigidity/tree/0f57950bad66f2fda295ae905effbfd204c46819)已公开较早的分离构造。本次另收后续两篇研究稿及对应检查，删除了指向未随包分发的旁支阅读链接。
4. 已有研究讨论了相同二点信息下的不同微结构和输运性质。[Skolnick 与 Torquato](https://arxiv.org/abs/2107.12856) 本文应单独审查的部分是指定任意有限观测、全方向稳定下限与松弛剪切最坏误差三者的组合。

## Finite checks

Use Python 3.12 with NumPy (tested with 1.26.4). From this folder run

```sh
python -B -m unittest discover -s checks -p "*.py" -q
```

The 37 checks cover rational certificates, a finite-window example, moment matching, geometrical constraints, local ranks and algebraic bounds. Discovery starts inside `checks` for compatibility with the historical imports. These tests do not certify infinite-volume homogenization, translation mixing, continuity of the family or the quantifiers in the theorem. The draft requires external mathematical review.
