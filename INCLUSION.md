# 玻璃刚性转变 XII　让玻璃内部的一块区域膨胀，能量由谁承担

**研究证明稿，2026 年 12 月 19 日。** [原子受力与振动谱](ACOUSTIC_SUPPORT.md) · [声学计数](DEBYE_BOUND.md) · [单个局部失配](MISMATCH.md) · [核验](checks/inclusion.py)

## 1　可以在同一份玻璃模型上做的三个加载

从一份已经松弛、强键无预应力的原子结构出发。全程固定化学键表和力常数。用 $K,G$ 表示无限大样品的夹持静态模量。先想象有三个不同的操作。

- **均匀夹持**。把外表面各方向都拉长同一相对量 $\epsilon$，内部充分松弛。宏观各向同性时，两倍能量除以体积和 $\epsilon^2$ 趋于 $9K$。
- **自由整体膨胀**。把每条强键的偏好长度都乘 $1+\epsilon$，角度偏好不变。边界自由时，等比例改变全体坐标即可，能量为零。
- **只改变内部一块**。取半径 $T$ 的球，只让键中点在球内的键偏好变长同样的比例。其余键的偏好不动，允许球外原子也松弛。球外材料能阻碍球内膨胀多少？记两倍残余能量除以球体积和 $\epsilon^2$ 为 $B_T$。先在线性化问题里让外界无限大，再增大 $T$。

第三个操作是一个局部本征应变试验。它测的是材料面对**空间不相容的偏好变化**能否产生抵抗。单个原子缺陷、外部施压、化学换键、改变局域弹性常数是不同操作。现实背景包括 [Ge–Se 玻璃的压力 Raman 研究](https://doi.org/10.1103/PhysRevB.71.174201)和[接近失稳时局部扰动能否用连续弹性描述](https://arxiv.org/abs/1312.2146)。这里给出固定结构的谐性基准，不能把它直接换算成 Raman 阈压或塑性事件的能垒。

### 定理 16　膨胀能量的两个极限

设材料满足[第 IX 篇](ACOUSTIC_SUPPORT.md)的平稳遍历、有限作用程、硬核和系数界，宏观张量各向同性，$K,G>0$。记 $\mathcal B_\infty$ 为剔除局部角恒等关系后，有限支撑自应力能涉及的行组中属于无限连通分量的部分。频率累计数 $\mathcal N_+$ 只计严格正频率，按物理体积归一。

**(a) 局部冗余全都彼此隔开。** 若 $\mathcal B_\infty$ 为空，几乎必然且在平均意义下，

$$
\boxed{\displaystyle\lim_{T\to\infty}B_T=0.} \tag{61}
$$

若进一步 $s_*=0$，那么对每个有限 $T$，$B_T=0$ 已经精确成立，这里的能量按下确界取。这个结论不涉及频谱。存在许多彼此独立的小环时，$B_T$ 可在小尺寸很大，仍不影响 (61)。

**(b) 普通低频上界及共同运动。** 假设第 IX 篇的 (M) 成立，并且 $\mathcal N_+(\omega)\le C\omega^3$ 对所有充分小的 $\omega>0$ 成立。则

$$
\boxed{\displaystyle B_T\ \xrightarrow[L^1]{T\to\infty}\
 B_{\rm dil}=\frac{36KG}{3K+4G},\qquad
\frac1{B_{\rm dil}}=\frac1{9K}+\frac1{12G}.} \tag{62}
$$

这里 $L^1$ 针对样品随机性，因而也有依概率收敛。不要求无局域零模。若只知 $D_*=\liminf_{\omega\downarrow0}\mathcal N_+(\omega)/\omega^3<\infty$，沿某个确定尺度列有相同 $L^1$ 极限，且 $\limsup_{T\to\infty}\mathbb E B_T=B_{\rm dil}$。可在该尺度列中再取几乎处处收敛的子列。只有下极限条件时，本文没有推出每个尺度的收敛。

球可以换成任一固定、体积非零、有界且边界体积为零的形状再按 $T$ 放大。能量分母用该区域体积。平滑相对膨胀轮廓 $\epsilon\beta(x/T)$ 则用 $T^3\int|\beta|^2$ 代替体积。对光滑紧支撑轮廓，上述结果同样成立。下文给出任意张量轮廓的公式。

**物理含义。** 在一族满足 (b) 的理想网络中，如果刚性转变附近 $G/K\to0$，则 $B_{\rm dil}/G\to12$。这里要先在各成分上做大尺寸极限。即使体积模量仍相当大，一块内部膨胀所留下的能量也会随剪切模量消失。当 $K/G\to0$ 时则 $B_{\rm dil}/K\to9$。这些比例没有预言接近转变时所需的最小球半径。

各向同性连续弹性中的这种形状无关性属于经典 [Bitter–Crum 定理，见 Fratzl、Penrose 与 Lebowitz 定理 2](https://arxiv.org/pdf/math-ph/9811019#page=27)。这里要证明的是**何时能从允许退化和严格零模的原子矩阵恢复该结果**，以及哪一种网络即使有同样的均匀静态模量，也不能用于这个连续介质替换。

## 2　从原子偏好到行空间的投影

仍取第 IX 篇的质量内积和去局部冗余后的带权矩阵 $D$，$g_E=D(Ep)$ 表示均匀仿射应变的行变化。长度行取键中点，角组取中心原子为锚点 $c_\alpha$。用下式指定原子偏好，已除去 $\epsilon$，

$$
Y_T(\alpha)=g_{E(c_\alpha/T)}(\alpha),\qquad
E(x)=\sum_{l=1}^d b_l(x) E_l . \tag{63}
$$

$E_l$ 是固定对称矩阵，先取 $b_l\in C^\infty_c(\mathbb R^3)$。$E=\beta I$ 时，角偏好不变，长度行是 $\beta(c_\alpha/T)\sqrt{\kappa_\alpha}\ell_\alpha$。其他对称张量同时改变长度与角偏好。每个角组的局部恒等方向自动被排除。将原子速度写成除以 $\epsilon$ 后的实际位移。令

$$
J_{T,\lambda}(E)=\frac1{T^3}\inf_{v\in\ell^2_m}
\big\{\|Dv-Y_T\|^2+(\lambda/T)^2\|v\|_m^2\big\},\qquad \lambda\ge0 . \tag{64}
$$

$B_T=J_{T,0}(\mathbf1_{B_1}I)/|B_1|$。$\lambda/T$ 有角频率量纲。正的 $\lambda$ 表示按质量加微弱回复力，也可看成在虚频处作线性响应。该参数用来控制未被强键限制的巨大位移。$\lambda=0$ 完全放开附加回复力。

有限支撑位移在 $\ell^2_m$ 中稠密，$D$ 有界，所以 (64) 等于将外部固定在零位移的边界不断移远后的极限。$v$ 在球外同样可以动。不要求零参数时下确界由某个平方可和位移达到。写 $H=DD^*$，$P_0$ 是单样品平方可和行空间投影到 $\ker D^*$。由正交投影及谱定理，

$$
\begin{aligned}
T^3J_{T,0}&=\|P_0Y_T\|^2,\\
T^3J_{T,\lambda}&=\left\langle Y_T,
  \frac{(\lambda/T)^2}{H+(\lambda/T)^2}Y_T\right\rangle\qquad(\lambda>0).
\end{aligned} \tag{65}
$$

也可由二次型对偶直接得到正参数的等价形式

$$
T^3J_{T,\lambda}=\sup_w \big\{2\langle w,Y_T\rangle-\|w\|^2
                    -(T/\lambda)^2\|D^*w\|_m^2\big\}.
\tag{66}
$$

这些公式同时说明 $\sqrt{J}$ 对行载荷的 Lipschitz 常数至多为 $T^{-3/2}$。没有假设原子 Hessian 在去掉零模后有统一谱隙。

## 3　先证有限团的极限，并给出尺寸上界

第 IX 篇式 (31) 证明单样品 $\ker D^*$ 是有限支撑自应力的闭线性张成。不同 $\mathcal B$ 分量没有共同原子，故 $P_0$ 按这些分量正交分块，在 $\mathcal B$ 外为零。任一有限分量 $C$ 上，$g_F$ 的限制在所有有限支撑平衡场上配对为零，因为 $g_F=D(Fp)$。这是讨论缓变偏好时与[独立随机偏好](MISMATCH.md)的本质差别。

在直径不超过 $R$ 的有限分量上，从 $E$ 减去一个分量内常值。对光滑轮廓，剩余逐行至多是 $C_E R/T$。对球的指示函数，只有距球面至多 $R$ 的行可能有贡献。直径超过 $R$ 的分量用投影收缩性，计入轮廓支撑内全部原行平方和。令 $T\to\infty$ 再令 $R\to\infty$，用遍历定理即得 (61)。$\mathcal B$ 本身为空时 $P_0=0$，所有有限支撑加载的下确界均是零。

更精确地，当没有无限分量时，记 $d_\alpha$ 为所在分量的锚点直径，在 $\mathcal B$ 外取零。对球只需计算球内**且同一分量里还有球外锚点**的行。用平稳性先按 $d_\alpha$ 再对位置积分，球内厚度为 $d$ 的边带占比为 $1-(1-d/T)_+^3$。所以

$$
\mathbb E B_T\le
\left\langle\sum_\alpha |g_I(\alpha)|^2
          [1-(1-d_\alpha/T)_+^3]\right\rangle
\le \left\langle\sum_\alpha |g_I(\alpha)|^2
          \min\{1,3d_\alpha/T\}\right\rangle .
\tag{67}
$$

尖括号按单位物理体积归一。对于平滑紧支撑轮廓，先在各分量上选使常值减除后平方误差最小的常矩阵。若分量内只有一部分行落在轮廓非零区，取常值零，同时利用有一个零值点可知每个非零值至多 $C_E\min(1,d_\alpha/T)$。若全部落在非零区，取其中一个值。故 $\mathbb E J_{T,0}\le C_E\langle\sum_{\alpha\in\mathcal B}\min(1,d_\alpha^2/T^2)\rangle$。特别地，有有限二阶直径矩就得到 $O(T^{-2})$。大团的尾部没有任何矩时仍有趋零结论。

## 4　有回复力时的精确极限，允许多个独立运动

这里先不设 (M)，不要求 $f=0$，不要求 $\mathbb C$ 可逆，也不加任何低频谱假设。使用平稳空间

$$
\mathcal U=\ker D_{\rm st},\qquad
\mathcal V=\ker D_{\rm st}^*,\qquad
Z(x)=P_{\mathcal V}g_{E(x)}=Z_{E(x)}.
$$

$\mathcal V$ 包括局部平衡场。它比[第 XI 篇](DEBYE_BOUND.md)的 $\mathcal R$ 可能更大。仍然有 $Z(x)\in\mathcal R$。取第 XI 篇式 (53) 的有界一阶矩
$L(k)u=\{\sum_i (d_{\alpha i}\cdot u_i)\, k\cdot(p_i-c_\alpha)\}_\alpha$，
在本篇中 $d_{\alpha i}$ 为行向量系数，与第 3 节的分量直径 $d_\alpha$ 无关。定义

$$
A(k)=P_{\mathcal V}L(k)|_{\mathcal U},\quad
\mathcal D u=\sum_{j=1}^3 A(e_j)\partial_j u,\quad
\mathcal D^* z=-\sum_{j=1}^3 A(e_j)^*\partial_j z .
$$

$A(k)$ 取值在 $\mathcal R$，因 $L(k)u=D[(k\cdot p)u]$ 可逐有限窗使用。$\mathcal U,\mathcal V$ 可为无限维。以下积分用 $\hat u(k)=\int e^{-ik\cdot x}u(x)dx$，范数沿用质量或行内积，复数空间按实部配对。

### 定理 17　多场的局部应变极限

对每个固定 $\lambda>0$，几乎必然且在 $L^1$ 中

$$
\begin{split}
\lim_{T\to\infty}J_{T,\lambda}(E)
 =J_\lambda(E)
 &=\inf_{u}\int_{\mathbb R^3}\big(\|\mathcal D u-Z\|_{\rm st}^2
                     +\lambda^2\|u\|_{\rm st}^2\big)dx\\
 &=\int\left\langle\widehat Z(k),
       \lambda^2[\lambda^2+A(k)A(k)^*]^{-1}\widehat Z(k)
       \right\rangle_{\rm st}\frac{dk}{(2\pi)^3}.
\end{split}\tag{68}
$$

用 $\lambda\downarrow0$ 定义

$$
J_0^{\rm cont}(E)=
\int {\rm dist}_{\rm st}^2
    \big(\widehat Z(k),\overline{\operatorname{ran} A(k)}\big)
                     \frac{dk}{(2\pi)^3}.
\tag{69}
$$

无条件有 $\limsup_T J_{T,0}\le J_0^{\rm cont}$ 几乎必然。同一上界也适用于期望。若有第 1 节的低频上界，则 $J_{T,0}\to J_0^{\rm cont}$ 于 $L^1$。若只有 $D_*<\infty$，$L^1$ 子列收敛及期望的上极限等式仍成立。

这里 $u(x)$ 在每个宏观位置可以选平稳的零能运动，反映玻璃中可能存在的独立滑动。固定参数的极限用原子问题和其对偶各作一次试场即可得到。这一方法与[退化介质中的双尺度变分思想](https://arxiv.org/abs/1712.00333)有关。下面不给网络附加离散 Korn 不等式，也不用预设强网具有单一连续位移场。

### 4.1　上界

先取 $u(x)=\sum_a \phi_a(x)u_a$，$\phi_a$ 光滑紧支撑，$u_a\in\mathcal U$，求和有限。令

$$
v_T(i)=T\sum_a\phi_a(p_i/T)u_a(i)
            +\sum_b\eta_b(p_i/T)v_b(i).
$$

展开第一项的 $D$，锚点的常值由 $Du_a=0$ 抵消。主项为
$\sum_{a,j}(\partial_j\phi_a)(c_\alpha/T)L(e_j)u_a$。第二项的主项为 $\sum_b\eta_b(c_\alpha/T)D_{\rm st}v_b$。全部余项的范数除 $T^{3/2}$ 后趋零，由有限程、二阶 Taylor 余项及固定平稳场的二阶矩遍历平均即得。质量项中只有第一项留下。

把 $\eta_b$ 取为 $E$ 各系数和各 $\partial_j\phi_a$，它们只有有限多个。分别选平稳 $v_b$ 使 $D_{\rm st}v_b$ 抵消对应行系数在 $\mathcal V^\perp$ 中的投影到任意精度，利用
$\mathcal V^\perp=\overline{\operatorname{ran}D_{\rm st}}$。固定逼近后先令 $T$ 增大，由遍历定理取二次型极限，再让误差趋零，得到 (68) 第一行的上界。所有逼近序列可以取为可数。

### 4.2　下界

对 (66) 取有限和

$$
w_T(\alpha)=\sum_a\psi_a(c_\alpha/T)z_a(\alpha)
       +T^{-1}\sum_b\zeta_b(c_\alpha/T)w_b(\alpha),\qquad z_a\in\mathcal V .
$$

记 $z(x)=\sum_a\psi_a(x)z_a$，系数仍取光滑紧支撑。展开 $T D^*w_T$，因每个 $z_a$ 平衡，得到主项
$-\sum_{a,j}(\partial_j\psi_a)(p_i/T)L(e_j)^*z_a+
\sum_b\zeta_b(p_i/T)D_{\rm st}^*w_b$。
用 $\overline{\operatorname{ran}D_{\rm st}^*}=\mathcal U^\perp$ 消去垂直于 $\mathcal U$ 的部分，过程与上界相同。由 (66) 得到

$$
\liminf_T J_{T,\lambda}\ge
\sup_z\int\big(2\operatorname{Re}\langle z,Z\rangle_{\rm st}
       -\|z\|_{\rm st}^2-\lambda^{-2}\|\mathcal D^*z\|_{\rm st}^2\big)dx .
$$

两端的试空间在相应一阶算子的图范数中都稠密。具体地，取分布导数使 $\mathcal D u\in L^2$ 的 $L^2$ 场，先卷积磨光，再作大半径截断。与截断的交换子由 $C/R$ 乘原场范数控制。已磨光的场可以在通常 $H^1$ 范数下作有限维、光滑紧支撑逼近。对 $\mathcal D^*$ 一样。若原概率空间不先假设可分，只需考虑由有限个输入和 $A(e_j),A(e_j)^*$ 的有限次作用所生成的可分闭子空间。

作 Fourier 变换，每个 $k$ 的原问题矩阵是 $iA(k)$。在两端分别配方，都得到 (68) 第二行。极小解和极大解由加 $\lambda^2 I$ 的正算子求逆给出，可测并具有所需图范数。故上下界相等。取零位移及硬核计数给 $J_{T,\lambda}$ 确定常数上界，从而也有 $L^1$ 收敛。谱定理和控制收敛给 $J_\lambda\downarrow J_0^{\rm cont}$。由 $J_{T,0}\le J_{T,\lambda}$ 得无条件上界。

### 4.3　为什么足够少的低频模能允许撤去回复力

若直接将 $\lambda=0$ 代入 (66)，试反力必须在每份样品中**严格平衡**。前面把平衡误差逼近到任意小仍然不够。这里正是低频谱发挥作用的地方。

令所有行载荷锚点落在 $TQ$ 内，$Q$ 为固定立方，$\|Y_T\|^2/T^3\le C_E$ 对 $T\ge1$ 成立。取任意 $\delta>0$，把 (65) 的严格正频率分成不超过 $\delta/T$ 和更高的两段。高段的乘子至多 $\lambda^2/(\delta^2+\lambda^2)$。低段用压缩到 $TQ$ 的正投影的迹控制其算子范数。第 IX 篇式 (30) 给出该迹的期望恰为 $|Q|T^3\mathcal N_+(\delta/T)$。于是

$$
0\le\mathbb E[J_{T,\lambda}-J_{T,0}]
\le C_E\left[
 |Q|T^3\mathcal N_+(\delta/T)+\frac{\lambda^2}{\delta^2+\lambda^2}
 \right].
\tag{70}
$$

这是一条有限尺度不等式。正谱累计数没有包含任何精确零模。它也可反过来给出用两次静力计算下界一个低频带内正模数的办法。

若 $\limsup_{\omega\downarrow0}\mathcal N_+(\omega)/\omega^3\le D<\infty$，固定 $\lambda,\delta$ 后令 $T\to\infty$，第一项至多 $|Q|D\delta^3$。再取 $\lambda\downarrow0$ 及 $\delta\downarrow0$，用三角不等式和 (68) 得到 $L^1$ 结论。例如在一致选定速度单位后，取 $\delta=\lambda^{2/5}$，两项之和为 $O(\lambda^{6/5})$。这只界定撤去正参数所带来的平均误差，没有给出 (68) 的均匀化速率。

若只有 $D_*<\infty$，取 $\omega_j\downarrow0$ 使 $\mathcal N_+(\omega_j)\le(D_*+1)\omega_j^3$。固定 $\delta$ 时只用 $T=\delta/\omega_j$。先对每个 $\lambda_h,\delta_h$ 选足够大的 $j(h)$，再让 $\lambda_h,\delta_h,\lambda_h/\delta_h$ 均趋零。由同一估计可使 $T_h$ 严格增大，且 $J_{T_h,0}$ 在 $L^1$ 中趋于 (69)。注意 $T_h$ 随 $\delta_h$ 取子列，不能直接把 $\delta$ 放到一个未证明一致的极限里面。

以上证明对每个有界、紧支撑、几乎处处连续的宏观轮廓仍适用。可在 $L^2$ 中用光滑轮廓逼近，差值的原子行平方和除以 $T^3$ 由遍历定理或小方块的上下和收敛到相应平稳平均。用 (65) 后的 Lipschitz 界即可。故球和第 1 节的其他区域都可以用。

## 5　从多场结果还原普通弹性

### 5.1　共同运动何时够用

现在假定 $\mathbb C$ 正定，满足第 IX 篇的 (M)。记 $\mathcal Z=\{Z_F:F=F^{\mathsf T}\}$，$P_{\mathcal Z}$ 是在 $\mathcal V$ 中的正交投影。由 (M)，

$$
\langle A(k)u,Z_F\rangle_{\rm st}
  =v(u)\cdot(\mathbb C F)k
  =\langle Z_{v(u)\otimes k},Z_F\rangle_{\rm st}.
$$

对于平移场 $b$，$A(k)b=Z_{b\otimes k}$。故 $\overline{\operatorname{ran}A(k)}$ 在 $\mathcal Z$ 内含有全部 $Z_{b\otimes k}$，其余部分垂直于 $\mathcal Z$。这就把 (69) 化为

$$
J_0^{\rm el}(E)=\int
   \min_{b\in\mathbb C^3}
    W\big(\widehat E(k)-b\otimes n\big)\,\frac{dk}{(2\pi)^3},
\qquad n=k/|k| . \tag{71}
$$

$W$ 对复输入按实、虚部分别求值并相加，只看对称部分。$k=0$ 是零测集。即使 (M) 不成立，取平移场子空间也始终得到
$J_0^{\rm cont}(E)\le J_0^{\rm el}(E)$。
因此 (71) 对原子松弛能量是一个无条件的渐近上界。单靠均匀夹持模量并没有给出等号。

### 5.2　球内膨胀

记 $M=K+4G/3$，$P_n=n\otimes n$。各向同性时
$W(b\otimes n)=G|b-(b\cdot n)n|^2+M|b\cdot n|^2$。
膨胀输入 $I$ 的交叉项只涉及纵向，配方得到

$$
\begin{aligned}
b_{\rm opt}&=(3K/M)n,\qquad E_{\rm res}(n)=I-(3K/M)P_n,\\
W(E_{\rm res})&=9K-\frac{9K^2}{M}
          =\frac{36KG}{3K+4G}.
\end{aligned}
$$

与方向无关。对 $E(x)=\beta(x)I$ 用 Plancherel 即得 (62)。若平稳核恰为三种平移，$b$ 的平方范数为 $\rho_m|b|^2$，正参数的对应式为

$$
J_\lambda(\beta I)=\int |\widehat\beta(k)|^2
\left[9K-\frac{9K^2 |k|^2}{M |k|^2+\rho_m\lambda^2}\right]\frac{dk}{(2\pi)^3}. \tag{72}
$$

如另有满足[第 XI 篇条件 (L)](DEBYE_BOUND.md)的局域零模，且去掉它们后只剩三种平移，正参数应使用参与质量 $M_e$。当 $M_e=\rho_e I$ 时把上式中的 $\rho_m$ 改为 $\rho_e$。一般 (M) 只保证静态 (71)，不保证有限 $\lambda$ 也能使用单一质量。

### 5.3　球内剪切和一个不含材料常数的关系

取 $E_0=E_0^{\mathsf T}$ 且 $\operatorname{tr}E_0=0$。相同轮廓输入 $E=\beta E_0$，令 $\beta$ 径向。将残余能量除以 $W(E_0)\int|\beta|^2$，记普通弹性预测为 $r_G$。取 $E_0=I$ 的对应比例为 $r_K$。对 (71) 先在 $b$ 上配方，再取方向平均，非零无迹 $E_0$ 给

$$
\begin{aligned}
\min_b W(E_0-b\otimes n)
&=2G|E_0|^2-4G^2\left[
 \frac{|E_0 n|^2-(n^\mathsf T E_0 n)^2}{G}
 +\frac{(n^\mathsf T E_0 n)^2}{M}\right],\\
r_K&=\frac{4G}{3K+4G},\qquad
r_G=\frac{9K+8G}{5(3K+4G)},\qquad
\boxed{\ r_K+5r_G=3\ }. \tag{73}
\end{aligned}
$$

用到了 $\overline{|E_0n|^2}=|E_0|^2/3$ 和
$\overline{(n^\mathsf TE_0n)^2}=2|E_0|^2/15$，上横线为球面平均。这里一个体积方向、五个无迹方向，每个都按自己的均匀夹持能归一。比例只由 $K/G$ 决定。更一般的张量情形见[第 XIII 篇](LOCAL_TEST.md)。

## 6　什么数据能区分这两个极限

[第 VIII 篇的构造](INTERMEDIATE_PHASE.md)在 $t=1$ 处一侧有 $K=5/3,G=1$，$f=s_*=0$。若错误地只看宏观模量就套用连续弹性，会得到 $B_{\rm dil}=20/3$。真正的原子问题中每个有限区域都满足 $B_T=0$。均匀夹持能 $9K=15$ 和内部局域能量零可以同时出现。把大样品边缘也强制随球形膨胀变形会测到另一量，无法检验这个差别。

精确按平均约束配平的 GeSe₄ 强网若 $f=0$，同样必有 $s_*=0$，内部膨胀试验的强网极限一定为零。若有长链、共边等带来的零模，就不能这样推断。网络可能同时有冗余和自由运动，是否保留局部膨胀能需要继续算 (65)。实际弱作用和预应力也可能改变核，不能直接从完整玻璃的有限温模量断言强网满足 (62)。

实际做数值检验时，为同一个键表分别计算夹持的 $K,G$ 和球形偏好载荷的能量。固定半径先增大外界，记录外界半径的收敛。随后增大球半径并对球心取样。依次核对 (62)、(73) 以及按同一质量、行刚度计算的 (70)。若只做周期胞，可以把盒长先增大到包含远场，再看半径序列。固定球体积分数的周期胞会保留均匀应变约束，不能直接使用稀释的单球极限。对预应力、断键、真实升温的计算须另行报告，本篇公式没有包括这些能量。

[第 XIII 篇](LOCAL_TEST.md)给出反向推理。如果只观察到大尺寸单球膨胀响应达到 (62)，可以不先假设频谱规律，直接限制哪些受力区域必须贯通。
