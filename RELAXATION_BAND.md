# 强网的刚性差异在什么频带能看见

**定理 74，研究稿。** [定理 72 的两侧估计](WEAK_CHANNELS.md) · [定理 73 的解析方法](PREDICTION_LIMIT.md) · [有限核验](checks/relaxation_band.py) · [能否据此反演静态模量](STATIC_INFERENCE.md) · [实际 Ge–Se 频谱](research/GESE_SPECTRA.md)

## 1　为什么同一对材料静载相差很多，快速测量却接近

考虑如下可检验的假设。键伸缩与键角弯曲在观察时间内保持弹性，绕键扭转还可以通过一个内部自由度缓慢松弛。快速加载时这个自由度来不及动，低频时它可以卸力。如果两块材料的静载差别来自强共价网能否单独承载，想用振动实验找出差别，就要知道这个松弛过程会在哪个时间尺度进入**整体**模量。

我们从[三维原子网络](WEAK_CHANNELS.md)推出一条尺度律。记 $m=64(2k-1)^2$ 为每根承力柱的段数。以高频扭转权重 $t_\infty$、低频残余权重 $t_0$ 和局部参考时间 $\tau$ 为输入。在
$$
        D:=m t_\infty\ \text{充分大},\qquad m t_0\ \text{充分小}
$$
时，有一段以
$$
                   \omega\ \asymp\ (D\tau)^{-1}
$$
为尺度的频带。**在这段频带按对数频率积分，强网不能承载的一侧，在每个加载方向都比强网能承载的一侧耗散得更多。** 差值有统一正下界。两侧高频极限的相对差却至多为 $C\exp(-c\sqrt D)$。

这里的 $k$ 是构造参数，同时也是共同结构统计的阶数。改变量测阶数无法改变一块既成样品的弛豫时间。每根柱都只有少数薄弱段的特定几何，才让 $m$ 进入以下结论。未把任意非晶结构都当作由这种柱拼成。

### 1.1　假设和可观测量

P、Q 为定理 72 的两个成员。分别取 $q_P\ge q_+>p_b$ 和 $q_Q\le q_-<p_b$，保持 $q_\pm$ 与渗流临界值的距离固定。$p_b$ 为三维简单立方格独立键渗流阈值。P 称硬侧，Q 称软侧，专指强网。两者具有共同的有限阶原子读数和自由秩。所有二面角采用同一条局部物理规则。以 $s$ 表示无量纲 Laplace 变量，单位时间为 $\tau$。第 $j$ 个二面角的能量权在本构方程中换成
$$
 t_j(s)=t_0+(t_\infty-t_0)\frac{d_j s}{1+d_j s},
 \qquad 0\le t_0<t_\infty\le1,\qquad 1/B\le d_j\le B .           \tag{R1}
$$
$d_j$ 按参与该行的四个原子及其相对位置给定，$B\ge1$ 固定。它允许不同环境的时间 $d_j\tau$ 有一定分散。取 $d_j=1$ 即单一局部时间。强行保持原权。每条弱行等于一个弹性弹簧和一个 Maxwell 元件并联，$t_0=0$ 时只剩后者。采用线性、小应变、无预应力、忽略惯性的准静态模型，角频率 $\omega>0$ 取 $s=i u,\ u=\omega\tau$，时间因子为 $e^{i\omega t}$。

记 $\Phi_j(s)$ 为样品 $j=P,Q$ 的有效模量矩阵。对称应变空间按 Frobenius 内积归一。方向读数为 $E:\Phi_j(s)E$，它在正实参数下等于两倍松弛能密度。储能和损耗分别为
$$
       G'_j(u)=\Re\Phi_j(iu),\qquad G''_j(u)=\Im\Phi_j(iu).
$$
取单位工程剪切的对称部分作 $E$，相应方向的读数就是工程剪切模量。对给定实应变振幅，单位体积每周期耗散为 $\pi E:G''_j(u)E$。一个方向的单次读数不包含其余方向。

[Maxwell 本构的线性推导](https://link.springer.com/article/10.1007/s11043-022-09567-8)、[机械弛豫谱的一般背景](https://nvlpubs.nist.gov/nistpubs/jres/066/4/V66.N04.A09.pdf#page=1)和[网络结构改变整体弛豫谱的例子](https://pmc.ncbi.nlm.nih.gov/articles/PMC6467080/)说明了这一建模动机。下文直接对原子行证明所需的谱公式。未使用这些文献标定 Ge–Se 玻璃。

### 1.2　定理的强度

用 $I$ 表示六维对称应变空间上的单位阵，$\succeq$ 表示两边相减半正定。存在 $a,b,c_*,D_0,\epsilon_0>0$，$a<1<b$，只依赖固定物理参数、$B$ 和 $q_\pm$，使 $D\ge D_0$、$mt_0\le\epsilon_0$ 时有
$$
\begin{aligned}
 G''_Q(u)&\succeq c_* I && (a/D\le u\le b/D),\\
 \frac{2}{\pi}\int_{a/D}^{b/D}
               \big(G''_Q(u)-G''_P(u)\big)\,\frac{du}{u}
    &\succeq c_* I . &&
\end{aligned}                                                        \tag{R2}
$$
对任意给定的方向，该频带内总能找到软侧损耗更高的频率。第二式没有要求某个点上所有方向同时如此。第 6 节还给出选择一组有限频点的办法。以上常数未数值标定。

## 2　从局部本构到宏观正谱

将 $t_0$ 那部分弹簧加入强行，另取 $t_\infty-t_0$ 那部分作为可松弛行。局部应变 $v$ 的后者有内变量 $h$，弹性伸长为 $v-h$，黏性伸长为 $h$。两端受力相等，即 $v-h=d_j s h$，消去 $h$ 得 (R1)。正实 $s$ 可等价地极小化 $|v-h|^2+s d_j|h|^2$，这里 $v,h$ 已含相应行权的平方根。复频率下直接解线性平衡方程。

使用[式 (P3)](PREDICTION_LIMIT.md)的记号。$\mathcal P$ 投影到上述所有行的平衡应力空间，$Y$ 将 $E$ 送到所投影的仿射行，$J$ 嵌入可松弛行，$L=\operatorname{diag}(d_j)$。先松弛位移，再令 $d=L^{1/2}h$，得到
$$
 \inf_d\{\|YE-\mathcal P J L^{-1/2}d\|^2+s\|d\|^2\},\qquad
 T=\mathcal P J L^{-1}J^*\mathcal P,\quad 0\le T\le BI .
$$
对 $s>0$ 配方给 $\Phi(s)=Y^*s(sI+T)^{-1}Y$。投影是实算子，在复数上按复线性延拓。对 $s=iu\ne0$，辅助变量的方程仍可逆，同一消元公式给复模量。有限样品里位移的公共零模并不改变任何行。无需求复数的最小值。

记 $W(t)$ 为所有二面角使用同一实权 $t$ 的有效矩阵。由自伴算子谱分解，存在正半定矩阵测度 $\mu$，使
$$
 \boxed{\quad\Phi(s)=K+\int_{(0,B]}\frac{s}{s+\rho}\,d\mu(\rho),
 \qquad K=W(t_0),\qquad K+\mu((0,B])=W(t_\infty).\quad}           \tag{R3}
$$
零谱子空间恰为不使用可松弛行的平衡应力。原因是 $L^{-1}$ 一致正定，故在平衡应力空间上 $\ker T=\ker J^*$。亦可先证明有限夹持结论。以每体积为单位，包含零点的谱质量有统一的仿射上界。各正有理 $s$ 的实松弛能都有[平稳极限](research/LAYER_LIMIT.md)。在 $s=\infty$ 展开得到全部谱矩，紧支撑上它们唯一确定测度。因此全序列弱收敛，非零虚轴上的连续核也收敛。极限在零点的质量等于 $W(t_0)$，因实权单调下界和任意逼近该下确界的有限弱能试场给出双向夹逼。不能单靠弱收敛推出零点质量收敛。

### 2.1　直接能读出的量

(R3) 给出
$$
 \begin{aligned}
 G'(u)&=K+\int_{(0,B]}\frac{u^2}{u^2+\rho^2}\,d\mu(\rho),\\
 G''(u)&=\int_{(0,B]}\frac{u\rho}{u^2+\rho^2}\,d\mu(\rho),\\
 \frac{2}{\pi}\int_0^\infty G''(u)\frac{du}{u}
       &=W(t_\infty)-W(t_0).
 \end{aligned}                                                     \tag{R4}
$$
末式逐方向应用非负积分换序，再用 $\int_0^\infty \rho\,du/(u^2+\rho^2)=\pi/2$。谱质量归一由**两个静态弹性问题**给出。任意方向记 $\phi(s)=E:\Phi(s)E$，有
$$
            \phi(u)/\sqrt2\ \le |\phi(iu)|\le\sqrt2\,\phi(u).       \tag{R5}
$$
因各复核都在闭第一象限，模的和与和的模相差至多 $\sqrt2$ 倍，各模又介于对应实轴核的 1 和 $\sqrt2$ 倍之间。式 (R5) 比较复模的绝对值，不分别比较储能和损耗。

## 3　快到什么程度会看不出两者的差异

由局部时间上下界，实 $s>0$ 时
$$
       c_B\,\eta(s)\le t_j(s)\le C_B\,\eta(s),\qquad
       \eta(s)=t_0+t_\infty\min(1,s).
$$
例如用 $t_j(s)=(t_0+t_\infty d_js)/(1+d_js)$ 分 $s\le1$、$s\ge1$ 检查。故实轴上可以使用[定理 61](STRUCTURAL_PREDICTION.md)。所有局部行仍只读至多四颗原子。局部刚体控制常数至少为 $c\eta(s)$，因为权 1 时它有共同正下界。上界常数统一。由此
$$
 \frac{|\phi_P(s)-\phi_Q(s)|}{\phi_P(s)+\phi_Q(s)}
             \le \operatorname{sech}\!\big(c k\sqrt{\eta(s)}\big).
$$

(R3) 在割平面上把每个扇形 $0\le\arg s\le\theta<\pi$ 映到自身。$\phi(s)$ 在该域没有零点。置
$$
 H(s)=\frac{\sqrt{\phi_P(s)}-\sqrt{\phi_Q(s)}}
           {\sqrt{\phi_P(s)}+\sqrt{\phi_Q(s)}} .
$$
有 $|H|<1$，在实轴上 $|H(s)|\le\exp(-c k\sqrt{\eta(s)})$。在上半平面对 $\log|H|$ 应用[定理 73 第 3 节](PREDICTION_LIMIT.md)的调和测度估计。$[u/2,2u]$ 从 $iu$ 所见的调和测度为 $\arctan(3/4)/\pi$，该区间 $\eta(s)\ge\eta(u)/2$。故
$$
 \mathcal D(u)=\frac{|\phi_P(iu)-\phi_Q(iu)|}
                        {|\phi_P(iu)|+|\phi_Q(iu)|}
              \le \operatorname{sech}\!\big(c' k\sqrt{\eta(u)}\big).
                                                                    \tag{R6}
$$
相对误差是对完整复数取模。即使两个损耗都极小，仍可对损耗的**绝对差**给出上界。由 $W(t_\infty)\preceq CI$ 和 $k\asymp\sqrt m$，
$$
 \|G''_Q(u)-G''_P(u)\|
       \le C\exp(-c\sqrt{D\min(1,u)}).                            \tag{R7}
$$
这里及下文取谱范数。相同估计对实部差也成立。令 $u\to\infty$ 得高频极限的差至多 $Ce^{-c\sqrt D}$。这一步用到**结构资料相同**，单由两边模量同一数量级推不出 (R7)。

## 4　慢的一端留下多少损耗

### 4.1　软侧的逆一阶矩

由 (W1)，$W_Q(0)=0$，且 $W_Q(t)\preceq Cmt I$。实静态能量是非负仿射函数族的下确界，故单调且凹。对小 $s>0$，用最大弱权控制所有行并用凹性，
$$
\begin{aligned}
 0\preceq\Phi_Q(s)-K_Q
 &\preceq W_Q(t_0+B t_\infty s)-W_Q(t_0)\\
 &\preceq W_Q(Bt_\infty s)-W_Q(0)
 \preceq C D s I .
\end{aligned}
$$
结合 (R3)，令 $s\downarrow0$，
$$
          \int_{(0,B]}\rho^{-1}\,d\mu_Q(\rho)
                  =\Phi'_Q(0+)\preceq C D I .                    \tag{R8}
$$
$D$ 的因子不能普遍删掉。取 $D\ge1$，在 $s=1/D$ 每个局部权至少为 $c_B/m$，由 (W1) 有 $\Phi_Q(1/D)\succeq c_1 I$。$K_Q\preceq Cmt_0I$，减小 $\epsilon_0$ 可使 $K_Q\preceq(c_1/2)I$。于是
$$
 \int_{(0,B]}\frac1{1+D\rho}\,d\mu_Q(\rho)\succeq(c_1/2)I.
$$
$\rho<a/D$ 部分不超过 $Ca I$，由 (R8) 得出。$\rho>b/D$ 部分不超过 $C/b$ 倍的单位阵，由总质量界得出。取充分小的 $a$ 和充分大的 $b$，
$$
              \mu_Q([a/D,b/D])\succeq(c_1/4) I .                 \tag{R9}
$$
积分区间与 $(0,B]$ 自动取交。$u,\rho$ 同时在这个区间时，损耗核至少为 $ab/(a^2+b^2)$。由此得到 (R2) 第一式。对 $0<u\le a/D$ 再用 (R8) 和 (R9) 得到
$$
                     c D u I\preceq G''_Q(u)\preceq C D u I.
$$

**零残余权。** $t_0=0$ 时软侧的储能为 $o(u)$，损耗除以 $u$ 趋向正定矩阵 $\Phi'_Q(0+)$。确实，被积核分别除以 $u$ 后用 $1/\rho$ 控制并逐点取极限。硬侧的储能趋向 $W_P(0)\succeq cI$，损耗趋零。此处的极限先固定材料，未给硬侧低频导数设上界。$t_0>0$ 时同一推理应用于 $G'_Q-K_Q$，此时两侧都有静态平台。

### 4.2　整带的超额损耗

对两侧用 (R4) 相减。$K_P\succeq c_2I$、$K_Q\preceq C\epsilon_0 I$，而高频极限差至多 $Ce^{-c\sqrt D}$。因此减小 $\epsilon_0$，增大 $D_0$ 后，
$$
    \frac2\pi\int_0^\infty \big(G''_Q(u)-G''_P(u)\big)\,\frac{du}{u}
                \succeq(c_2/2)I .
$$
为保留下界，只需从上面控制带外的差。

* $u<a/D$ 时，忽略非负的硬侧损耗，软侧由 (R8) 积分至多 $CaI$。
* 取 $D_0>b$。在 $b/D\le u\le1$，由 (R7) 得带外积分的范数至多 $2C\int_{\sqrt b}^\infty e^{-cv}dv/v$。
* 在 $u\ge1$，由 (R3) 的谱支撑与总质量，损耗范数至多 $CB/u$。把这与 (R7) 取几何平均，带外积分的范数至多 $C\sqrt B\exp(-c\sqrt D/2)$。

依次选 $a$ 小、$b$ 大、$D_0$ 大，三项和连同 $2/\pi$ 因子小于 $c_2/4$。这就证明 (R2) 第二式。扩大区间仍保留 (R9)，重新取较小的 $c_*$ 即可同时满足两式。证明中用不到临界渗流处的任何预印本结论。

## 5　不同局部时间下，预测误差的指数尺度还能达到吗

可以，仍须容许个别频率的巧合。取 $0<v\le1/2$、非零 $E$，记 $h_v=t_0+t_\infty v$。在 $m t_0\le\epsilon_0$ 下，不要求 $D$ 大。对 $A>0$ 有
$$
   \frac1v\left|\left\{u\in[v,2v]:
        \mathcal D(u)<\operatorname{sech}\!\big(A k\sqrt{h_v}\big)
                   \right\}\right|\le C e^{-c A}.                  \tag{R10}
$$
从而在每个这样的倍频程，$-\log|H(iu)|$ 的平均值上下同阶于 $k\sqrt{h_v}$。常数与 $k,v,t_0,t_\infty,E$ 无关。下界来自 (R6)，上界由 (R10) 积分。

**证明。** 归一 $|E|=1$。在右半平面取 $F(\zeta)=H(\zeta^2)$。它是模不超过 1 的解析函数。在小的正实点 $x$，
$$
 \phi_P(x^2)\ge c,\qquad
 \phi_Q(x^2)\le C m(t_0+t_\infty x^2).
$$
后一个不等式由 (R1)、单调性及 (W1)。只要右边与硬侧之比小于 $1/4$，
$$
        -\log|F(x)|=2\operatorname{artanh}
           \sqrt{\phi_Q(x^2)/\phi_P(x^2)}
                \le C k\sqrt{t_0+t_\infty x^2}.
$$
取充分小的固定 $\gamma>0$ 及
$$
        x=\gamma\min\{\sqrt v,\ 1/(k\sqrt{t_\infty})\}.
$$
因 $m\asymp k^2$，减小 $\epsilon_0,\gamma$ 后比值条件成立。此选取还给
$$
                    -\log|F(x)|\le C k\sqrt{h_v}\,x/\sqrt v .
                                                                    \tag{R11}
$$
若最小值取第一项，用 $x/\sqrt v=\gamma$。若取第二项，右边去掉 $C$ 后至少为 $\gamma$，而左边有固定上界。

在[定理 73 第 4.1 节](PREDICTION_LIMIT.md)取曲线 $\zeta=\sqrt v\,\psi(r)$、$\psi(r)=\sqrt{ir}$、$1\le r\le2$。满足 (R10) 中严格小于的改成小于等于，得闭参数子集，记长度为 $\ell$。若 $\ell>0$，其 Green 势 $U$ 满足 $\sup_{\rm curve\ subset} U\le C+\log(1/\ell)$。又有 $U(x)\ge c x/\sqrt v$，因为对 $0<y=x/\sqrt v\le\gamma$，
$$
       \log\left|\frac{y+\overline{\psi(r)}}{y-\psi(r)}\right|
       =\tfrac12\log\left(1+
          \frac{4y\Re\psi(r)}{|y-\psi(r)|^2}\right)\ge c y .
$$
在曲线子集上 $|F|\le\exp(-A k\sqrt{h_v})$。以 $U$ 作比较，用最大值原理及 (R11) 得
$$
 \frac{c A k\sqrt{h_v}}{C+\log(1/\ell)}\,\frac{x}{\sqrt v}
      \le-\log|F(x)|\le C' k\sqrt{h_v}\,\frac{x}{\sqrt v}.
$$
整理即得 (R10)。此处在**小正实点**取值，避开了正残余权使软侧静态平台不再为零的困难。证明也未把分散的局部时间合成为一个虚构的共同时间。

## 6　哪些推论可以用于设计测量

**用有限组频率读出带积分。** 写 $y=\log u$。单个损耗核为 $g(y-\log\rho)=1/(2\cosh(y-\log\rho))$，其一阶导数绝对值至多 $1/4$。记 $M_j=\|W_j(t_\infty)-K_j\|$，则矩阵 $G''_Q-G''_P$ 关于 $y$ 的 Lipschitz 常数至多 $(M_Q+M_P)/4$，由正谱逐方向积分。取 $L_*=\log(b/a)$，将频带按对数等分成 $N$ 段，在各段的几何中点 $u_j=(a/D)\exp((j-1/2)L_*/N)$ 取样。由中点到两端的距离积分，
$$
 \left\|\frac2\pi\int_{a/D}^{b/D}(G''_Q-G''_P)\,\frac{du}{u}
    -\frac{2L_*}{\pi N}\sum_{j=1}^N (G''_Q-G''_P)(u_j)\right\|
       \le \frac{(M_Q+M_P)L_*^2}{8\pi N}.                         \tag{R12}
$$
每种材料在每点另有范数不超过 $\delta$ 的读数误差时，右边再加 $4L_*\delta/\pi$。总误差小于 $c_*/2$ 即保留至少一半的差值。由此存在与柱的段数无关的有限取样数。需要先知道待检验的频带和误差余量，不能据此给真实材料指定固定数量的频点。

**怎样解释阴性结果。** 假定从独立结构数据确定 $m$，从局部本构确定 $t_0,t_\infty,\tau,B$，并核实两侧离强网起点的距离和惯性可忽略的范围。满足这些条件后若测不到 (R2) 预期的带积分差异，便能排除这套参数和结构机制的组合。若没有独立时间或谱的约束，有限组动态读数对静态承载的反演另有[严格限制](STATIC_INFERENCE.md)。

这里的高频极限是忽略惯性的本构极限。在发生传播、共振、结构老化、非线性或热激活改键时，需重新建模。定理没有用单一 Maxwell 机制拟合真实 Ge–Se，也没有把 $\tau$ 解释成玻璃化温度或整个网络唯一的松弛时间。
