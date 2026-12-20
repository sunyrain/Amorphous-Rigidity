# 玻璃刚性转变 XXVI　弱扭转、有限拉伸和五 Se 链的刚度

**研究证明稿，2026 年 12 月 19 日。** [固定端奇异曲面](HELIX_FOLD.md) · [全网振动数](HELIX_SPECTRUM.md) · [放开端部的玻璃](HELIX_NETWORK.md) · [复算](checks/helix_response.py)

## 1　为什么要先把两种变硬分开

弱作用可能在两种尺度上改变玻璃。第一种是原来不同的承载部分能够相对滑移，加一点连接后大尺度运动被锁定，见[第 XV 篇](WEAK_LOCKING.md)。第二种是整个强键网已经有剪切模量，个别局部构型却有很大的位移放大倍数。本文精确计算第二种。即使背景距离失去刚性还有余量，微弱扭转也可能产生与扭转刚度平方根成正比的**模量增量**。

关于临界网络中弱弹簧如何通过位移放大影响刚性，已有 [Wyart 等的随机网研究](https://doi.org/10.1103/PhysRevLett.101.215501)。下文从一条指定的锗硒链出发。平方根本身没有唯一的物理解释。要判断一份原子模型是哪种机制，应同时查看强网基线、近奇异构型的分布，以及加弱力前后的最低固定端频率。

## 2　定理 43　软方向被多大的扭转力抬起

沿用第 XXIV 篇的单位和符号。取 $t$ 为横穿奇异面的有向参数。先用 $t=\tau$ 的末端二面角族 (191)，其后也允许端部固定、内部沿 $-tV$ 位移的构型族 (207)。注意这里 $t$ 不再表示末端键长。各族在 0 处的右、左核都为 $V,q$，令
$$
 \beta=-q^{\mathsf T}A'_0 V>0,\qquad \ell z=q^{\mathsf T}B_0 z .
\tag{222}
$$
$A_t,B_t$ 是九行的内部和端部矩阵，$z$ 是端部四点的 12 维位移。两族的 $\beta$ 依次为 $b,2A_2$。右端共同平移 $z_R$，左端不动时 $\ell z=P\cdot z_R$。

对连续四原子的有向二面角取参考值附近的光滑分支。每条链共四个，转轴为第 2、3、4、5 根键。逐个乘 $\sqrt{\kappa_\phi}$，导数分内部和端部列为 $C_t,D_t$。弱能量是这些加权变化平方和的 $\epsilon/2$ 倍。取 $\epsilon>0$，$\kappa_\phi$ 为正的能量单位。也允许用其它光滑弱行，只要
$$
 a_w=|C_0 V|^2>0 .
$$
对这里的四个扭转恰有
$$
 \boxed{\qquad a_w=4\kappa_\phi/J^2,\qquad
 \omega_{\rm pin}^2(t,\epsilon)=
 \frac{\beta^2t^2/\gamma^2+\epsilon a_w}{mN}
                  +o(t^2+\epsilon).\qquad}
\tag{223}
$$

把内部位移 $x$ 消去，记两倍线性响应能为
$$
 z^{\mathsf T}G_\epsilon(t)z=
 \min_x\big\{|A_t x+B_tz|^2+\epsilon |C_t x+D_tz|^2\big\}.
$$
存在与 $z,t,\epsilon$ 无关的常数，使在一个固定小邻域 $|t|\le t_0,\ 0<\epsilon\le\epsilon_0$ 有
$$
 \left\|G_\epsilon(t)-
       \frac{\epsilon a_w\,\ell^{\mathsf T}\ell}
       {\beta^2t^2+\epsilon\gamma^2 a_w}\right\|
 \le C (|t|+\epsilon)\frac{\epsilon}{t^2+\epsilon}.
\tag{224}
$$
尤其 $\|G_\epsilon\|\le C\epsilon/(t^2+\epsilon)$。当 $t=r\sqrt\epsilon$，(224) 的主项就是下式的精确极限
$$
 \min_Y\{(\ell z-\beta rY)^2/\gamma^2+a_w Y^2\}
       =\frac{a_w(\ell z)^2}{\beta^2 r^2+\gamma^2 a_w}.
\tag{225}
$$
因此在一个宽度为 $O(\sqrt\epsilon)$ 的构型区内，额外端部刚度可以有强键量级。固定一个非零 $t$ 再趋于弱扭转时，它却是 $O(\epsilon)$。

### 2.1　证明

记相继六个单位向量为 $d_j$。键长、键角一阶不变时，相邻两个键组成的刚体框架有角速度，两个相邻框架的角速度之差是绕它们共有键的转速。第 XXIV 篇的 $V$ 从左静止端到右静止端，依次绕六个轴的转速为
$$
 J^{-1}(1,1,1,-1,-1,-1).
$$
确实，取前 $j$ 个转速乘轴方向的累加和 $\Omega_j$，逐根算 $\Omega_j\times d_j$，得到
$0,w^*,u^*-v^*,v^*-w^*,-u^*,0$，正好是速度之差，且末端累加为零。内部四项就是二面角导数，选择相反有向约定不改平方。端键长度改变也不影响该结果。

内部 Gram 阵在原点只有一个简单零特征值。对 $\epsilon$ 的一阶导数为 $a_w/(mN)$，对 $t$ 的首个非零项由 (195)、(207) 给出。局部光滑展开即得 (223)。

为证统一误差，把 $x=yV+X$，先消去 $X\perp V$。原点的八维法方程正定，在邻域内逆光滑且有界。消去后得到
$$
 d(t,\epsilon)y^2+2y\,h(t,\epsilon)z+z^{\mathsf T}K(t,\epsilon)z .
$$
其中 $h$ 为行向量。由强行向左核的投影，
$$
\begin{aligned}
 d(t,0)&=\beta^2t^2/\gamma^2+O(|t|^3),&
 d_\epsilon(0,0)&=a_w,\\
 h(t,0)&=-\beta t\ell/\gamma^2+O(t^2),&
 K(0,0)&=\ell^{\mathsf T}\ell/\gamma^2 .
\end{aligned}
$$
例如 $d(t,0)$ 就是把 $A_t V$ 投影到 $A_t(V^\perp)$ 的一维正交补后取模平方。$d\asymp t^2+\epsilon$。由于强行在任意非零 $t$ 都可精确消去，光滑分子 $dK-h^{\mathsf T}h$ 在整条 $\epsilon=0$ 上恒为零。对 $\epsilon$ 积分得到
$$
 dK-h^{\mathsf T}h
 =\epsilon\big(a_w\ell^{\mathsf T}\ell/\gamma^2+O(|t|+\epsilon)\big).
$$
分母 $d$ 与首两项和的差为 $O((|t|+\epsilon)(t^2+\epsilon))$。相除即得 (224)。这一分子消去正是控制 $|t|\gg\sqrt\epsilon$ 的必要步骤。

## 3　构型分布决定的三种线性响应

本节先把每条链的四端运动控制在同一 $z$。构型参数满足
$$
 \mathbb P(|t|\le u)=(u/t_0)^\alpha,\quad 0<u\le t_0,\quad \alpha>0 .
$$
符号可以偏向一侧。记 $R_\epsilon=\mathbb E G_\epsilon(t)$。由 (224) 得以下算子范数渐近
$$
\boxed{\quad
 R_\epsilon =
 \begin{cases}
 c_\alpha\,\ell^{\mathsf T}\ell\,\epsilon^{\alpha/2}
                    +o(\epsilon^{\alpha/2}),&0<\alpha<2,\\
 \dfrac{a_w}{\beta^2t_0^2}\ell^{\mathsf T}\ell\,
        \epsilon\log(1/\epsilon)+O(\epsilon),&\alpha=2,\\
 \epsilon\,\mathbb E[J_t^{\mathsf T}J_t]+o(\epsilon),&\alpha>2 ,
 \end{cases}
 \quad}\tag{226}
$$
其中
$$
 c_\alpha=\frac{\pi\alpha}{2t_0^\alpha\sin(\pi\alpha/2)}
       \frac{a_w^{\alpha/2}\gamma^{\alpha-2}}{\beta^\alpha},
 \qquad J_t=D_t-C_t A_t^{-1}B_t .
$$
前两项若 $\ell z=0$ 只给出对应的较小阶结论。若为普通连续密度 $p(t)$、$p(0)>0$，第一行中的 $\alpha=1$ 可写成
$$
 \mathbb E\, z^{\mathsf T}G_\epsilon(t)z
 =\frac{\pi p(0)\sqrt{a_w}}{\beta\gamma}(\ell z)^2\sqrt\epsilon
       +o(\sqrt\epsilon).
\tag{227}
$$
只需在小邻域内有这一密度，其余支撑处有统一的强行逆界。

**证明。** 第一种令 $|t|=\sqrt\epsilon\,r$，支配函数为 $C r^{\alpha-1}/(1+r^2)$。积分用
$\int_0^\infty r^{\alpha-1}(1+r^2)^{-1}dr=\pi/(2\sin(\pi\alpha/2))$。第二种直接积 $t/(\beta^2t^2+\epsilon\gamma^2a_w)$，(224) 的误差可积为 $O(\epsilon)$。第三种逐点固定 $t\ne0$，强行有唯一零残差位移，故 $G_\epsilon/\epsilon\to J_t^{\mathsf T}J_t$。也可由 $\epsilon=0$ 的值函数求导得到。用这个同一位移作试场，$\|G_\epsilon/\epsilon\|\le C/t^2$，支配收敛成立。所有结果仍以两倍能量计。

## 4　定理 44　没有弱力时，有限拉伸如何使链开始承载

这里取第 XXIV 篇的九个**非线性**几何偏好，左右端分别固定及沿轴平移 $s$。每条链均以其自身构型为无应力参考。设 $p(t)$ 在 0 连续且 $p(0)>0$，支撑在充分小的 $[-t_0,t_0]$ 中。令 $d_*=\beta^2/(4A_2)$，$\bar U$ 取各链在统一小邻域充分松弛后物理能量的平均。则
$$
 \boxed{
 \begin{aligned}
  \bar U(s,0)&=0 &&(-s_0<s\le0),\\
  2\bar U(s,0)&=C_+ s^{5/2}+o(s^{5/2}) &&(s\downarrow0),\\
  C_+&=\frac{16p(0)B^{5/2}}{15\gamma^2\sqrt{d_*}} .
 \end{aligned}}\tag{228}
$$
在拉伸侧 $2\partial_s\bar U\sim(5/2)C_+s^{3/2}$，$2\partial_s^2\bar U\sim(15/4)C_+\sqrt s$。因此在线性微分中消失的一批链，在正的小量有限形变下会逐步参与承载。构型分布换为第 3 节的幂次时，能量指数变为 $2+\alpha/2$。

**证明。** 第 XXIV 篇式 (202)–(204) 适用于两族。在第二族中参考行随 $t$ 同步更新，在 $s=y=0$ 时差恒为零，混合导数由 (222) 给出。固定 $\epsilon=0$，令 $h$ 为消去八维后有向残差的最小值，满足
$$
 h(s,t)=Bs-d_*t^2+O(|t|^3+|st|+s^2).
$$
$\partial_s h\ge B/2$，$h(0,t)\le-d_*t^2/2$。所以 $s\le0$ 时全部局部可达，$s>0$ 时只有 $|t|\le C\sqrt s$ 能有正代价。在 $t=r\sqrt s$ 下按 $[h]_+^2$ 积分，
$$
 \int_{\mathbb R}[B-d_*r^2]_+^2\,dr
  =\frac{16 B^{5/2}}{15\sqrt{d_*}} .
$$
一阶和二阶导数直接对原积分求导，第二次用
$2{\bf1}_{h>0}(\partial_s h)^2+2[h]_+\partial_s^2 h$。对固定小的正 $s$，两个边界点为单根，零测集不贡献。再缩放给所列系数。幂次分布只须把缩放的测度换成 $\alpha s^{\alpha/2}r^{\alpha-1}dr/t_0^\alpha$，此处对 $|t|$ 积分。

### 4.1　形变与扭转同时很小

把相对参考二面角变化的平方势直接加到非线性能。允许每条链在同一局部邻域内充分松弛，不追踪亚稳分支。对任意固定实数 $\sigma$ 有
$$
\begin{aligned}
 \lim_{\epsilon\downarrow0}
 \frac{2\bar U(\epsilon\sigma,\epsilon)}{\epsilon^{5/2}}
  &=p(0)\int_{\mathbb R}\Psi(\sigma,r)\,dr
       =:\mathcal F(\sigma),\\
 \Psi(\sigma,r)&=\min_{Y\in\mathbb R}
     \left\{\frac{(B\sigma-\beta rY+A_2Y^2)^2}{\gamma^2}
                              +a_wY^2\right\}.
\end{aligned}\tag{229}
$$
这个积分在两侧都有限。它把有弱扭转时的小应变系数与无弱力时的正拉伸系数连起来
$$
\begin{aligned}
 \lim_{\sigma\to0}\mathcal F(\sigma)/\sigma^2
    &=\pi p(0)B^2\sqrt{a_w}/(\gamma\beta),\\
 \lim_{\sigma\to+\infty}\mathcal F(\sigma)/\sigma^{5/2}
    &=C_+,\\
 \lim_{\sigma\to-\infty}\mathcal F(\sigma)/|\sigma|^{3/2}
    &=\frac{8p(0)a_w B^{3/2}}{3\beta\sqrt{A_2}} .
\end{aligned}\tag{230}
$$
特别地，在同一个过渡函数中，正拉伸和负压缩的大参数渐近不同。极限次序是先取 (229)，再令 $\sigma$ 变化。

**证明。** 记强行差为 $f$，弱行差为 $g$。先把 $t=\sqrt\epsilon r,\ s=\epsilon\sigma$ 固定为这一尺度。$y=0,X=0$ 给 $2U=O(\epsilon^2)$，故最优位移满足 $|f|=O(\epsilon), |g|=O(\sqrt\epsilon)$。联合导数 $(A_0,C_0)$ 内列单射，故在小邻域内有
$$
 |y|+|X|\le C(|f|+|g|+|s|).
$$
因此 $y=O(\sqrt\epsilon)$。再用八维强行可逆和 $A_0V=0$，得 $X=O(\epsilon)$。在 $y=\sqrt\epsilon Y,X=\epsilon Z$ 下，$f/\epsilon$ 的首项为 $A_0 Z$ 加上端部、混合及二阶向量，它们在 $q$ 上的内积为 $B\sigma-\beta r Y+A_2Y^2$。$g/\sqrt\epsilon\to C_0 VY$。在有界集一致收敛，先消去 $Z$ 得点态极限 $\Psi$。

为交换积分与极限，$|r|$ 有界时始终用零试场。若 $|t|\ge C_1\sqrt{|s|}$，取 (202) 的近零根 $|y|\le C|s|/|t|$，令强行精确为零。具体地 $\partial_yH(0,0,t)=-\beta t+O(t^2)$，在 $|y|\le c_0|t|$ 内导数同号且模至少 $\beta |t|/2$，取 $C_1$ 足够大即得根。此时 $|X|\le C(|s|+|ty|+y^2)$，弱行平方代价至多 $C\epsilon s^2/t^2$。因而 $2U/\epsilon^2$ 有 $C_\sigma/(1+r^2)$ 的支配函数。缩小 $t_0$ 可取密度有界。由此证明 (229)。

在 $\sigma\to0$ 时以 $Y=\sigma y$ 代入，最优 $y$ 有界。上段同样的零试场和近根给 $\Psi/\sigma^2\le C/(1+r^2)$。积分极限是 (225)，$\ell z=B$。在 $\sigma\to+\infty$ 时 $r=\sqrt\sigma\,v$，$Y=\sqrt\sigma\,y$，将括号内代价除以 $\sigma^2$。逐点极限为 $[B-d_* v^2]_+^2/\gamma^2$。在充分大的 $|v|$ 处用零残差小根给 $C/v^2$ 的统一界。得第二式。

在 $\sigma\to-\infty$ 时同样以 $\sqrt{|\sigma|}$ 缩放两变量，把代价只除以 $|\sigma|$。极限须满足 $-B-\beta vy+A_2 y^2=0$，其中模较小的根给最小扭转代价。其模为
$$
 y_-(v)=\frac{\sqrt{\beta^2v^2+4A_2B}-\beta |v|}{2A_2}.
$$
可直接用这条根作上界，故可积支配成立。代入 $\beta |v|=2\sqrt{A_2B}\sinh u$ 得
$\int_{\mathbb R}y_-(v)^2dv=8B^{3/2}/(3\beta\sqrt{A_2})$。证明完毕。

## 5　哪些是网络结论

第 3、4 节是**给定端部运动**后的平均。只有从背景的最优运动算出各条链的 $\ell z$，并允许它们回过头改变周围网络，才能得到宏观刚度增量。后者在[第 XXVII 篇](HELIX_NETWORK.md)证明。上面的非线性过渡没有直接等同于试样的应力应变曲线。

有一项全网谱结论已经可以直接得到。在第 XXV 篇第 3 节的背景条件下，取选定五 Se 链都属于这里的小邻域，弱作用只加在这些链上。存在固定常数 $c,C>0$ 使充分小的 $\epsilon,\omega$ 下
$$
 c\omega^3+\nu_\epsilon(c\omega)\ \le\
 \mathcal N_{+,\epsilon}(\omega)\ \le\
 C\omega^3+\nu_\epsilon(C\omega),
\tag{231}
$$
$\nu_\epsilon$ 是包含弱行的固定端计数。确实，把 (213) 的两个矩阵按行增广 $(A_t,\sqrt\epsilon C_t)$ 和 $(B_t,\sqrt\epsilon D_t)$。同一平移相消，(214) 的常数一致，(215) 的证明不要求矩阵是方阵。对称正定的背景未变，极小极大给 (231)。

由 (223)，若 $|t|$ 的小量分布阶为 $\alpha$，$\omega\ll\sqrt\epsilon$ 时全网正频累计数在统一常数内为 $\omega^3$，而 $\sqrt\epsilon\ll\omega\ll1$ 时为 $\omega^3+\omega^\alpha$。固定 $\epsilon>0$ 后还可由 (135) 得到低频精确三支系数，因固定端逆在该 $\epsilon$ 下有界。其声速须使用加弱力后的真实张量。这里的 $\sqrt\epsilon$ 是**局部振动**的频率量级。全网仍有任意低频的长波，没有给整个玻璃打开正谱隙。

在这个模型里，光滑正密度同时预言了三条可区分的趋势。弱力为零时出现至少一次方的低频累计数，加入扭转后最下方的这批模式被抬起，拉伸时即使扭转为零也会有越来越多的五链达到局部可达边界。物理解释仍取决于端部投影、结构制备、预应力及其它弱力。任何一项单独观察都不能指定刚性转变的成分。
