# 玻璃刚性转变 XIII　从一次内部膨胀反推剪切由谁承担

**研究证明稿，2026 年 12 月 19 日。** [加载定义和正、零参数极限](INCLUSION.md) · [自应力的支撑](ACOUSTIC_SUPPORT.md) · [有限维核验](checks/inclusion.py)

## 1　局部测量能反推多少宏观弹性

设无预应力的有限程强键网络具有正定的宏观夹持张量 $\mathbb C$，其余假设沿用[第 XII 篇](INCLUSION.md)。删掉局部角度恒等关系后，取所有可以参加有限支撑自平衡反力的行组，以共享原子判相连。**只保留其中属于无限分量的组**，得到 $\mathcal B_\infty$。让全部原子仍可以动，测这个剩余网络的夹持张量 $\mathbb C_\infty$。由删行的单调性，

$$
0\preceq\mathbb C_\infty\preceq\mathbb C .
$$

什么时候第二个不等式是等号？这决定了能否在不损失任何静态弹性的情况下，去掉所有只参与孤立冗余、甚至从不参与有限自平衡的约束。理想的玻璃中间相有时被设想为剪切已出现而冗余尚未贯通。这里给出一种不用直接搜索所有自应力、也不用振动谱的检验。

### 定理 18　一个宏观加载和一个局部加载

假定宏观夹持张量各向同性，$K,G>0$，不要求样品分布统计各向同性。先按第 XII 篇做单球局部膨胀，得到 $B_T$。取 $B^\sharp$ 为 $\limsup_T\mathbb E B_T$，也可以取几乎每一份样品的 $\limsup_T B_T$。则

$$
0\le B^\sharp\le B_{\rm dil}=\frac{36KG}{3K+4G}.
$$

如果 **$B^\sharp=B_{\rm dil}$**，必有
$$
\boxed{\quad \mathbb C_\infty=\mathbb C,\qquad
     \mathbf1_{\mathcal B_\infty^c} Z_F=0\quad\text{对所有 }F. \quad} \tag{74}
$$

$Z_F$ 是原始网络在均匀应变 $F$ 下的最优平稳反力。结论涵盖五个剪切与形变方向，以及它们同体积应变的耦合。**只测一次膨胀类型**指在大半径极限外推同一种局域载荷，另需从同一材料取得 $K,G$。单个有限半径的值不足以作此判断。

即使没有达到上界，只要 $B^\sharp>0$，就必须有 $\mathcal B_\infty$，且其自身具有某些非零静态模量。下面还将给出接近上界时，全部模量损失的数值上限。这些必要条件在 $f>0$、存在多种独立滑移或低频正模过多时仍然成立。

## 2　把所有有限团的贡献严格分离

记 $J_{T,0}^\infty$ 为第 XII 篇 (64) 在 $\mathcal B_\infty$ 的行上计算的量，载荷也按同一组限制。用有限程平方可和核的闭包性质，第 IX 篇式 (31) 给

$$
J_{T,0}(E)=J_{T,0}^\infty(E)+J_{T,0}^{\rm fin}(E).
\tag{75}
$$

这里的加法对同一份样品和每一个 $T$ 都精确成立。事实上，$\ker D^*$ 中的反力按自应力支撑的分量正交分解。每个有限支撑反力在任一分量上截取后都仍平衡，且每个删行子网的平衡反力补零后仍是全网的平衡反力。因此 (65) 的投影恰是分块投影。$J_{T,0}^{\rm fin}$ 只来自有限分量。它按第 XII 篇第 3 节趋于零，球形试验有式 (67) 的有限团部分上界。

保留无限组的规则可能要看整幅样品才能判断，但确定后依然平移协变，矩阵的作用距离和系数上界不变。第 XII 篇上界证明只需这些性质，夹持的平稳投影公式也适用。特别是保留网可以缺秩，可以有大量零模。定义对任一半正定弹性张量 $C$

$$
\mathcal Q_C(E)=
 \int_{\mathbb R^3}\min_b
 (\widehat E(k)-b\otimes n): C :
       \overline{(\widehat E(k)-b\otimes n)}
              \,\frac{dk}{(2\pi)^3},
\qquad n=k/|k|.
$$

写作 $F:C:F$ 时自动取对称部分。最小值按有限维最小二乘取。即使随 $n$ 秩有变化，积分仍可由一列加正参数的有界最小化问题得到。用 (75) 和第 XII 篇定理 17，只取三种平移作宏观试场，得

$$
\limsup_{T\to\infty}J_{T,0}(E)
 \ \le\ \mathcal Q_{\mathbb C_\infty}(E)
 \ \le\ \mathcal Q_{\mathbb C}(E).
\tag{76}
$$

几乎必然和先取期望再作上极限两种说法都成立。这里没有用 (M)，没有设 Debye 渐近，也没有把大尺寸静态极限的存在当前提。

设 $\Delta=\mathbb C-\mathbb C_\infty\succeq0$。对 $E(x)=\beta(x)F$ 定义

$$
T_n b=\operatorname{sym}(b\otimes n),\qquad
\Gamma_n=T_n^*\mathbb C T_n,\qquad
R_n F=F-T_n\Gamma_n^{-1}(\mathbb C F)n .
$$

$\Gamma_n$ 在每个方向正定。$R_n$ 是应变空间中按 $\mathbb C$ 内积作的正交投影，投到 $T_n\mathbb R^3$ 的正交补。将原网最优的 $b$ 直接代入保留网，给出对 (76) 缺口的下界

$$
\mathcal Q_{\mathbb C}(\beta F)-\limsup_T J_{T,0}(\beta F)
 \ \ge\ \int |\widehat\beta(k)|^2
        (R_n F):\Delta:(R_n F)\ \frac{dk}{(2\pi)^3}.
\tag{77}
$$

对任一 $F$ 还有
$$
F:\Delta:F\ \ge\ \|\mathbf1_{\mathcal B_\infty^c} Z_F\|_{\rm st}^2.
\tag{78}
$$

因为取原网平稳极小化序列，其行残余强收敛到 $Z_F$。同一组位移在删行后的能量趋向 $\|\mathbf1_{\mathcal B_\infty} Z_F\|_{\rm st}^2$，给删行后的最小能上界。故保留张量完全相等时，原网最优反力必已全部保留。

## 3　各向同性时单球判据的定量版

用 $\mathbb C$ 的能量内积选择六个单位应变方向。$F_0=I/\sqrt{9K}$，其余 $F_j$ 为五个无迹方向的任意能量正交归一基。写

$$
\delta_K=F_0:\Delta:F_0,\qquad
\delta_G=\tfrac15\sum_{j=1}^5 F_j:\Delta:F_j,\qquad
d=\frac{4G}{3K+4G}.
$$

$\delta_K,\delta_G$ 分别是体积能的相对损失和五个无迹方向的平均相对损失，均在 $[0,1]$。即使 $\mathbb C_\infty$ 各向异性，仍有

$$
\boxed{\displaystyle
d\,\delta_K+(1-d)\,\delta_G
   \le 1-\frac{B^\sharp}{B_{\rm dil}} .}
\tag{79}
$$

**证明。** 单位球的 Fourier 权重径向。由第 XII 篇式 (72) 前的计算，

$$
R_n I=d I-3(1-d)(n\otimes n-I/3).
$$

其 $\mathbb C$ 能量恒为 $B_{\rm dil}$，体积部分占 $d$，无迹部分占 $1-d$。球面平均后交叉项为零，五个无迹方向平分能量。可直接用
$\overline{n_i n_j n_k n_l}=(\delta_{ij}\delta_{kl}+\delta_{ik}\delta_{jl}+\delta_{il}\delta_{jk})/15$
验证。将 (77) 除以球体积和 $B_{\rm dil}$ 即得 (79)。

两系数均严格为正。若右侧为零，$\Delta$ 在一整组基向量上二次型为零，半正定性迫使 $\Delta=0$，再用 (78) 得到 (74)。这也解释了膨胀如何测出剪切。膨胀区边界使最优松弛后剩余的应变随方向旋转，其无迹部分遍历了五个方向。

令 $\eta=1-B^\sharp/B_{\rm dil}$，则所有方向同时有

$$
\frac{F:\Delta:F}{F:\mathbb C:F}
 \le \min\{1,\ \delta_K+5\delta_G\}
 \le \min\{1,\ \eta\max(1/d,5/(1-d))\},\quad F\ne0.
\tag{80}
$$

第一步用非负矩阵的最大特征值不超过迹。靠近 $G=0$ 时 $d$ 很小，单球对体积损失的识别会变差。靠近 $K=0$ 时相反。若只关心平均剪切损失，可直接用 $\delta_G\le \eta/(1-d)$，不必付出式 (80) 里的因子 5。

**统计各向同性时更紧。** 若环境和规则都旋转不变，$\mathbb C_\infty$ 也各向同性。把它的体积、剪切模量记为 $K_\infty,G_\infty$，由 (76) 得

$$
B^\sharp\le \frac{36 K_\infty G_\infty}{3K_\infty+4G_\infty}.
\tag{81}
$$

任一模量为零时右侧按零计。故有非零的极限局部膨胀能就要求保留网体积、剪切均为正。利用 $K_\infty\le K,G_\infty\le G$ 还可分别反解

$$
K_\infty\ge\frac{4G B^\sharp}{36G-3B^\sharp},\qquad
G_\infty\ge\frac{3K B^\sharp}{36K-4B^\sharp}.
\tag{82}
$$

例如只知道均匀模量和同一强网膨胀能已达到普通弹性预测的某一比例，便可对保留网的静态响应给出下限。没有必要把所有原子是否参与承载预先二分。

## 4　任意各向异性张量都能设计一个加载

### 定理 19　一次合适的正膨胀

对任意正定的 $\mathbb C$，均存在对称矩阵 $F\succ0$ 使 $S=\mathbb C F\succ0$。任选这样的 $F$。对任一非零、紧支撑、几乎处处连续的有界标量轮廓 $\beta$，若

$$
\limsup_T J_{T,0}(\beta F)=\mathcal Q_{\mathbb C}(\beta F),
$$

或取期望后达到同样的上极限，则 (74) 成立。$F\succ0$ 表示三个主方向的偏好线应变均为正，一般同时需要指定键角的偏好。若测得 $\mathbb C I$ 已是正定矩阵，可直接使用纯键长膨胀 $F=I$。

**存在性。** 在正定矩阵锥内极小化
$\tfrac12 F:\mathbb C:F-\log\det F$，事先固定一套单位。它在有界处靠近奇异边界时发散，范数趋于无穷时二次项占优，严格凸性给唯一内点极小值。求导得 $\mathbb C F=F^{-1}\succ0$。只需一个合适比例，可对解再作整体正缩放。

**核心代数。** 证明
$$
\operatorname{span}\{R_n F:n\in\mathbb S^2\}=\operatorname{Sym}_3 .
\tag{83}
$$

设 $H:\mathbb C:(R_n F)=0$ 对所有方向成立。写 $B=\mathbb C H$ 和 $b=B:F$，于是
$$
b=(Bn)\cdot\Gamma_n^{-1}(Sn)\qquad\text{对所有 }n .
$$
$S$ 正定，故对称矩阵对 $(B,S)$ 有三条线性无关的实广义特征向量。将每一条按普通长度归一化为 $n$，$Bn=\mu Sn$。于是

$$
b=\mu q_n,\qquad 0<q_n=(Sn)\cdot\Gamma_n^{-1}(Sn)<F:\mathbb C:F .
$$

右侧严格不等式是因为 $q_n$ 是 $F$ 投到 $T_n\mathbb R^3$ 的能量，而 $T_n v$ 在 $n^\perp$ 内的二次型恒零，不能等于正定的 $F$。若 $b=0$，全部广义特征值为零，故 $B=0$。若 $b\ne0$，则 $(B/b,S)$ 的三个广义特征值都严格大于 $1/(F:\mathbb C:F)$。从而 $B/b-S/(F:\mathbb C:F)\succ0$。与正定 $F$ 作内积应为正，实际为 $1-1=0$，矛盾。得到 (83)。

$\widehat\beta$ 连续，且在某个避开原点的开球中非零。若 (77) 右端为零，则 $\Delta^{1/2}R_nF$ 在某个开方向域为零。$R_n$ 由 $\Gamma_n$ 的逆表示，在球面实解析，乘以 $\det\Gamma_n$ 后可用齐次多项式延拓。于是对全部方向为零。由 (83) 得 $\Delta=0$，定理证毕。

**各向异性误差尺度。** 在 $\mathbb C$ 内积的任一正交归一基中，记 $r(n)$ 为 $R_nF$ 的六维坐标。计算
$$
M_{\beta,F}=\int |\widehat\beta(k)|^2r(n)r(n)^{\mathsf T}\frac{dk}{(2\pi)^3}.
$$
同一证明说明其最小特征值 $\mu>0$。将 $\Delta$ 的六阶矩阵也用这组基表示。式 (77) 右端是两矩阵乘积的迹，至少为 $\mu\operatorname{tr}\Delta_{\rm basis}$。因此预测与观测的绝对缺口除以 $\mu$ 给全部方向相对损失之和的上界。轮廓过于扁长或材料高度各向异性时这个常数可能很小。

## 5　六次试验的总和为什么最多是三

仍取能量正交归一的 $F_0,\ldots,F_5$，允许各向异性，固定同一非零轮廓。记
$$
S_T=\frac{\sum_{a=0}^{5}J_{T,0}(\beta F_a)}{\int|\beta|^2}.
$$
它与所用正交归一基无关。每个 $R_n$ 都是六维空间内秩为三的正交投影，故

$$
\boxed{\quad\limsup_T S_T\le3,\qquad
 \limsup_T\mathbb E S_T\le3 .\quad}
\tag{84}
$$

同时
$\limsup_T S_T\le 3-\int|\widehat\beta(k)|^2
\operatorname{tr}(\Delta_{\rm basis} R_n)\,dk/[(2\pi)^3\int|\beta|^2]$
由 (77) 求和给出。若 (84) 在任一意义下取等，则 (74) 成立。因为可在基中放入第 4 节的 $F$，并且沿达到上界的同一尺度列，每个非负能量都必须达到各自的上界。对各向同性张量及径向轮廓，这正是第 XII 篇的 $r_K+5r_G$。当样品统计本身各向异性时，五个无迹方向应分别测量，不能只测一个就乘 5。

### 定理 20　用总和检查是否有独立滑移参与承载

若 (84) 在上述任一意义下取等，那么第 IX 篇的共同运动条件 (M) **必然成立**。反过来，若 (M) 成立且 $D_*<\infty$，则 $\limsup_T\mathbb E S_T=3$，并且几乎必然 $\limsup_T S_T=3$。若有完整低频上界，$S_T\to3$ 于 $L^1$。

**证明。** 第 XII 篇 (69) 在每个方向用 $\overline{\operatorname{ran} A(n)}$ 投影，(71) 只用它里面的三维平移像 $\mathcal L_n=\{Z_{T_n b}\}$。$\mathcal Z$ 是六维，$Z_{F_a}$ 是它的正交归一基。若在一组有正权重的方向上，$A(n)u$ 在投去 $\mathcal L_n$ 后仍与 $\mathcal Z$ 不正交，就会使六项残余和严格小于三。

具体地，对每个固定 $u\in\mathcal U$，唯一确定对称矩阵 $H_u(n)$ 满足
$P_{\mathcal Z} A(n)u=Z_{H_u(n)}$。它对 $n$ 线性。取等迫使
$$
R_n H_u(n)=0
$$
在对应开方向域中成立，由解析性延至所有方向。因此线性映射 $n\mapsto H_u(n)$ 的值总属于 $T_n\mathbb R^3$。下面说明这比“每个方向各有自己的平移”更强。

对任意 $x\in\mathbb R^3$，写 $x^\mathsf T H_u(n)x=p(x)\cdot n$。$p$ 是三分量齐次二次多项式。只要 $x\cdot n=0$，左边就是零，所以 $p(x)$ 平行于 $x$。因此在 $x_i=0$ 上有 $p_i=0$，可写 $p_i=x_i l_i(x)$，其中 $l_i$ 是线性函数。由 $x_i p_j=x_j p_i$ 得全部 $l_i$ 相同，写为 $v\cdot x$。故 $H_u(n)=T_n v$，这个 $v$ 与 $n$ 无关。与所有 $Z_F$ 配对，正是第 IX 篇的 (M)。这里允许 $\mathcal U$ 中有许多不参与应力的局域运动。

反向由第 XII 篇定理 17 及式 (71) 立即得到。只有 $D_*<\infty$ 时，用式 (70) 同时控制这六个有限载荷选出同一确定尺度列，再从 $L^1$ 收敛取几乎必然收敛子列，与 (84) 合用即可。

**可区分的物理判断。** 单球膨胀达到预测值已能证明所有静态模量保留在贯通区域。六项和达到 3 还排除了参与承载的额外独立滑移。若六项和偏小，可能是额外滑移，也可能来自超过普通上界的极软正模。若已经独立验证 $D_*<\infty$，期望的上极限严格小于 3 就可以否定 (M)。小半径上的缺口、软模被弱力抬升后的数据、有限温实验值都不能自动代入这些极限。
