# 玻璃刚性转变 XXVIII　低频过剩与弱扭转增量由同一组顺应性控制

**研究证明稿，2026 年 12 月 19 日。** [一般谱界](HELIX_SPECTRUM.md) · [单链扭转](HELIX_RESPONSE.md) · [静态顺应性](HELIX_NETWORK.md) · [代数复算](checks/helix_tail.py)

## 1　把同一件事测两次

拿到一份锗硒玻璃模型，删除五 Se 链的内部三颗原子后，对余网做局部静力试验，得到[第 XXVII 篇式 (234)](HELIX_NETWORK.md)的顺应性 $\mu_C$。它已经决定附近构型对弱扭转模量增量的贡献。另一个问题是，玻璃里究竟会增加多少低频态？端部能动，软模的频率会降低。又因声波和所有软链共享同一个背景，直接把各链振动数相加没有先验理由。

下面在有稳定承载背景和条件独立几何扰动的模型中计算低频首项。所需的力学修正仍是
$\Gamma_C^2=\gamma_C^2+\mu_C$。固定端部所算系数在宏观模量上偏大，在低频振动数上反而偏小。两边偏差可以用同一份计算检查。证明在有限窗内保留所有耦合，控制低频声波与软链之间、软链彼此之间的干涉，再取体积极限。

有关玻璃中的声波和准局域模可对照 [Wang 等对不同制备稳定性的数值研究](https://arxiv.org/abs/1804.08765)。数学上的相邻问题包括 [Flegel 对低电导随机图的最低几支本征向量研究](https://arxiv.org/abs/1801.05684)。下文研究带有强弹性背景、有限局部奇异块及可调弱扭转的向量算子。结论是**累计数**，没有证明任一具体本征向量的指数局域化。

## 2　定理 47　声学项与局部项同阶时可以精确相加

用第 XXVII 篇第 2 节的材料条件与相同记号。各链内部有同样的 Se 质量 $m$，$N_C=|V_C|^2$ 是未归一化的内部零模平方，$a_{w,C}=|C_0V_C|^2$。允许系数逐链变化并有确定上下界。各链的条件分布先取 $|t_C|$ 的精确 $\alpha$ 次分布。选任意 $\epsilon=\epsilon(\omega)\ge0$，满足
$$
 \omega\downarrow0,\qquad \frac{\sqrt\epsilon}{\omega}\longrightarrow\eta<\infty .
$$
记 $D_{\rm ac}$ 为**未加弱行的背景静态张量与全网总质量密度**计算出的三支声学累计系数。定义
$$
 D_{\rm loc}(\eta)=
 \left\langle\sum_C
 \left(\frac{\Gamma_C\sqrt{[mN_C-\eta^2 a_{w,C}]_+}}
                         {\beta_C t_0}\right)^\alpha\right\rangle .
\tag{244}
$$
则
$$
 \boxed{\quad
 \mathcal N_{+,\epsilon}(\omega)
   =D_{\rm ac}\,\omega^3+D_{\rm loc}(\eta)\,\omega^\alpha
    +o(\omega^3+\omega^\alpha).
 \quad}\tag{245}
$$
在普通有界连续正密度 $p_C(t)$ 情形，以 $\alpha=1$ 解释，$t_0^{-1}$ 换为 $2p_C(0)$。若只知道 $0<|t|<t_1$ 上的小量分布，且 $\mathbb P(|t_C|\le u\mid{\rm 背景})/u^\alpha\to b_C$ 有统一上界，则同样把 $t_0^{-\alpha}$ 换为 $b_C$，其余支撑处须有固定端逆界。均不允许在 0 有原子质量。

**怎样读余项。** $\alpha<3$ 时只确定 $\omega^\alpha$ 系数。$\alpha>3$ 时只确定 $\omega^3$ 系数，不能把 (245) 当成识别 $\omega^5$ 非声学累计项的证明。$\alpha=3$ 时两类贡献同时进入首项，精确为和。特别地第 XXV 篇的临界三次方下界可把 $\gamma_C$ 严格加强到 $\Gamma_C$。若 $\alpha<3$ 而 $D_{\rm loc}(\eta)=0$，(245) 本身只给 $o(\omega^\alpha)$。第 5 节证明严格越过全部软链的扭转尺度后会精确恢复声学系数。

### 2.1　最简的双重检验

设所有链的 $\beta,N,a_w,\gamma$ 相同，且密度在 0 为相同的 $p_0>0$。不加弱力时
$$
 \lim_{\omega\downarrow0}\frac{\mathcal N_{+,0}(\omega)}{\omega}
       =\frac{2p_0\sqrt{mN}}{\beta}\left\langle\sum_C\Gamma_C\right\rangle .
\tag{246}
$$
将它与 (236) 相乘，Cauchy 不等式给
$$
 \left(\lim\frac{\mathcal N_{+,0}(\omega)}{\omega}\right)
 \left(\lim\frac{W_\epsilon(F)-W_b(F)}{\sqrt\epsilon}\right)
 \ge
 \frac{2\pi p_0^2\sqrt{mN a_w}}{\beta^2}
              \left\langle\sum_C|\lambda_C(F)|\right\rangle^2.
\tag{247}
$$
这是一个消掉未知顺应性的必要条件。若各链的载荷投影很小，低频过剩再大也不强制出现可观的剪切增量。相同 $N,a_w$ 时，非零的局部首项随 $\eta$ 相对 $\eta=0$ 的比值为
$[1-\eta^2a_w/(mN)]_+^{\alpha/2}$。
对普通密度是一段平方根曲线。

## 3　倒过来数，弹性能量作内积

### 3.1　有限窗的精确换元

先取边长 $R$ 的背景外置零窗，$v$ 只支撑在其中。每条选定链的三颗内部原子同时纳入或同时排除，取所有触及本窗端部的链以及内部锚点在窗内的链。其余位移全零。与原外置零窗的差只在固定厚度边层，改变计数 $O(R^2)$。所有可动位移所涉的行都计入。以下先做有限维矩阵运算。

内部位移写成共同跟随左 Ge 的位移加上相对位移。将相对位移乘 $\sqrt m$，得 $w_C$。记 $R_0v$ 为各链跟随左 Ge 的质量加权副本。把背景位移空间的质量内积取为
$$
 \|v\|_e^2=\|v\|_{m,b}^2+\|R_0v\|^2 .
$$
这相当于把内部三颗 Se 的质量暂时记在相应左 Ge 上。令 $H$ 为在此内积下的背景正定算子，满足 $\|H^{1/2}v\|_e^2=\|D_bv\|^2$。它的低频计数由第 XX 篇给出，主项为 $D_{\rm ac}\omega^3$。背景质量有界，迁移只改变有限距离内的分配，平移场总质量未变。第 XX 篇的紧性比较仍成立。

按第 XXVII 篇 $Z$ 取四端相对于左 Ge 的位移。每链将内部矩阵质量归一化，写 $\mathcal A_t=A_t/\sqrt m,\ \mathcal C_t=C_t/\sqrt m$。令
$$
 g=H^{1/2}v,\qquad T=Z H^{-1/2},\qquad
 z_C=\mathcal A_{t_C} w_C+B_{t_C}(Tg)_C .
\tag{248}
$$
有 $\|T\|^2\le C_0$，$TT^*$ 就是第 XXVII 篇的 $K_R$，与背景质量取法无关。$w_C=\mathcal A_{t_C}^{-1}(z_C-B_{t_C}(Tg)_C)$。每个有限窗几乎必然可逆。于是能量和质量分别为
$$
 \|g\|_e^2+\|z\|^2+\epsilon\|Y(g,z)\|^2,\qquad
 \|\mathcal J(g,z)\|^2
$$
其中
$$
 \mathcal J(g,z)=(v,R_0v+w),\qquad
 Y_C(g,z)=\mathcal C_{t_C} w_C+D_{t_C}(Tg)_C .
$$
这里 $\mathcal J$ 第一项用原背景质量。频率严格小于 $\omega$ 的个数恰为
$$
 n_{>1}(Q),\qquad
 Q=\omega^2\mathcal J^*\mathcal J-\epsilon Y^*Y .
\tag{249}
$$
此处以链强行的实际**残差**作坐标，故无须假设 $\mathcal A_t^{-1}$ 在热力学极限一致有界。无无限空间平方可和零模，有限外置零窗也无严格核。

### 3.2　只保留可能达到阈值的方向

令 $0<d<1<M$ 固定。把背景 $H^{1/2}<d\omega$ 的输入和 $|t_C|<d\omega$ 的链先截掉。背景输入投影的改动是秩至多相应维数的改动，链处将 $w_C$ 及弱行输出置零也是固定有限秩改动。对 Gram 矩阵的秩代价至多再乘常数。每体积期望代价在 $R\to\infty$ 后至多为
$$
 C(d^3\omega^3+d^\alpha\omega^\alpha).
\tag{250}
$$
若先前截掉的背景方向仍出现在 $w_C$，恢复它们的输入只增加相同的秩代价。以下保留完整 $T$。截去 $H^{1/2}<d\omega$ 的只是 $v=H^{-1/2}g$ 的显式质量副本。

对内部矩阵有一致 Laurent 展开
$$
 \mathcal A_t^{-1}=-\frac{\sqrt m V q^{\mathsf T}}{\beta t}+O(1).
$$
可用 (222) 和八维互补块消元直接得到。设 $\eta_\omega=\sqrt\epsilon/\omega$，记
$$
 E_\omega={\bf1}_{[d\omega,M\omega]}(H^{1/2}),\quad
 S=\{C:d\omega\le |t_C|\le M\omega\},\quad
 L_C(g,z)=q_C^{\mathsf T}z_C-\ell_C(Tg)_C .
$$
在 $\omega\mathcal J,\sqrt\epsilon\,Y$ 中，保留以下三种输出
$$
\begin{aligned}
 U &= \omega\,(I,R_0) H^{-1/2}E_\omega g,\\
 X_C &= -\frac{\omega\sqrt m V_C}{\beta_C t_C}\,L_C(g,z)\quad(C\in S),\\
 Y_C' &= -\frac{\sqrt\epsilon\, C_0^{(C)} V_C}{\beta_C t_C}\,L_C(g,z)
                                \quad(C\in S).
\end{aligned}
\tag{251}
$$
$C_0^{(C)}$ 是第 $C$ 条链在奇异位置的弱行内列。$X$ 只占内部质量位置，质量输出为 $U+(0,X)$。弱输出为 $Y'$。

对这两个输出算子，省略项范数为 $O(1/M+\omega)$，常数可依赖 $\sup\eta_\omega$。背景高频部分由谱截断得到，$|t|>M\omega$ 上用 $C/|t|$，其余用一致有界的 Laurent 余项、$B_t-B_0=O(|t|)$ 及 $\|T\|\le C$。保留下来的输出和截断后的原输出范数均为 $O(1/d)$，故 (249) 的二次型误差范数至多 $C_d(1/M+\omega)$。先定 $d$ 再取 $M$，这一误差可小于任意固定阈值余量。

## 4　证明两类计数的相互干涉是低阶

### 4.1　先消去输出交叉项

在给定背景下，链属于 $S$ 的条件概率不超过 $C_M\omega^\alpha$。令 $\chi_S$ 是内部输出的相应投影。用 $\|\cdot\|_{\rm HS}$ 表示 Hilbert–Schmidt 范数。对 $U$ 的内部输出 $U_I$，
$$
 \mathbb E_t\|\chi_S U_I\|_{\rm HS}^2
 \le C_M\omega^\alpha\,\|U\|_{\rm HS}^2
 \le C_{d,M}\omega^\alpha\,\operatorname{rank}E_\omega .
$$
$U$ 在此不含链标记，$X$ 的算子范数有确定上界。因此 $U_I^*X+X^*U_I$ 的平方 HS 范数按单位体积取期望，先令 $R\to\infty$，是 $O_{d,M}(\omega^{\alpha+3})$。对固定阈值余量 $\xi>0$，模超过 $\xi$ 的奇异值数至多为平方 HS 范数除以 $\xi^2$。其余部分只移动阈值至多 $\xi$。所以计数达到 $\omega^\alpha+\omega^3$ 阶时可以去掉这项。

剩下算子为
$$
 Q'=U^*U+\sum_{C\in S}
  a_C L_C^* L_C,\qquad
 a_C=\frac{\omega^2(mN_C-\eta_\omega^2a_{w,C})}{\beta_C^2t_C^2}.
\tag{252}
$$
$a_C$ 可以为负。弱扭转的能量从判定不等式的另一边移来，本来就应当出现这个符号。

### 4.2　再控制输入空间中的耦合

取 $U_0=\omega H^{-1/2}E_\omega$ 作用于 $g$，值域只列声学截断子空间。因 $(I,R_0)$ 在所取内积下为等距嵌入，$U^*U=U_0^*U_0$。将 $U_0$ 与每个 $\sqrt{|a_C|}L_C$ 纵向叠成矩阵 $L$，令
$P=\operatorname{diag}(I,\operatorname{sgn}a_C)$，
零权重行省略。$Q'=L^*P L$。对任意 $b>0$，有惯性恒等式
$$
 n_{>b}(Q')=n_+(b^{-1}LL^*-P)-n_-(P).
\tag{253}
$$
证明只需分别消去对称块矩阵
$\left(\begin{smallmatrix}-bI&L^*\\L&-P\end{smallmatrix}\right)$
的两条对角块。$n_+$ 和 $n_-$ 分别是严格正、负惯性数。这样负权重行也得到控制，不能把它们在 (252) 中未经估计就删去。

$LL^*$ 的声学对角块为 $\omega^2H^{-1}E_\omega$，链块的每个对角元是
$$
 |a_C|\big(\gamma_C^2+\ell_C (TT^*)_{CC}\ell_C^{\mathsf T}\big)
       =|a_C|\Gamma_{C,R}^2 .
\tag{254}
$$
非对角元有两类。

- 背景与链交叉块只有 $T U_0^*$ 的相应行乘有界系数。给定背景后按 $\chi_S$ 取期望，平方 HS 范数至多 $C_{d,M}\omega^\alpha\operatorname{rank} E_\omega$。
- 两条不同链间是 $\ell_C(TT^*)_{CC'}\ell_{C'}^{\mathsf T}$ 乘有界系数。因两个标记条件独立，同时保留的概率至多 $C_M\omega^{2\alpha}$。$TT^*$ 的平方 HS 范数至多其秩乘统一范数界的平方，即 $O(R^3)$。故此类平方 HS 范数的条件期望至多 $C_{d,M}\omega^{2\alpha}R^3$。

按与第 4.1 节相同的奇异值截断，固定 $b$ 近于 1，(253) 右边的计数可以改用 (254) 的对角形式，代价是再留一个任意小的阈值余量和每体积
$O_{d,M,\xi}(\omega^{\alpha+3}+\omega^{2\alpha})$
的维数。这是 $o(\omega^3+\omega^\alpha)$。若 $a_C<0$，对角元 $b^{-1}|a_C|\Gamma_{C,R}^2+1$ 至少为 1，在小余量下仍严格为正，被 $n_-(P)$ 全部抵消。若 $a_C>0$，则按
$$
 |t_C|<
 \frac{\omega\,\Gamma_{C,R}}{\beta_C\sqrt b}
        \sqrt{[mN_C-\eta_\omega^2 a_{w,C}]_+}
\tag{255}
$$
计数，$b$ 可在 1 的任意小邻域内上下取值。背景则按频率低于 $\omega/\sqrt b$ 计数。

### 4.3　极限次序

为说明没有利用未知的谱连续性，以上严格计数先取两侧阈值。对无限算子的闭区间累计数做上界时，用稍大频率的有限窗开区间计数。做下界时用稍小频率的闭区间或严格计数。有限程、有界和边层维数保证期望谱测度弱收敛。所有上下界的频率因子最后都趋于 1，$\eta_\omega$ 也只被乘一个趋于 1 的因子。以下各处的频率比较可始终保留这层余量。

先固定阈值余量，取 $d$ 很小，$M$ 足够大。在 $R\to\infty$ 时，(254) 的 $\Gamma_{C,R}$ 由第 XXVII 篇第 3.4 节的单调逼近换成 $\Gamma_C$。对精确幂次或连续分布，先对独立标记取条件概率，有界连续的阈值函数允许这一替换。若仅假设小量幂次极限，可用阈值左右的任意小相对余量夹逼，或在正上界和 0 之间直接用幂次上下估计。$M$ 可取得大于 (255) 右侧除以 $\omega$ 的统一上界，亦超过声学频率截断所需的值。补回 $|t|<d\omega$ 或频率小于 $d\omega$ 所差由 (250) 控制。

然后令 $\omega\to0$。背景计数按第 XX 篇给 $b^{-3/2}D_{\rm ac}\omega^3+o(\omega^3)$。按 (255) 计算局部项的每体积期望恰为
$b^{-\alpha/2} D_{\rm loc}(\eta)\omega^\alpha+o(\omega^\alpha)$，使用有界支配，$\eta_\omega\to\eta$ 包括括号正部过零的情况。前两节的平方 HS 误差除以 $\omega^\alpha+\omega^3$ 趋零。$d$ 任意小，$M$ 可随后任意大，最后使所有阈值余量趋零，即得 (245)。证明没有假设任意一条链本身对应全网的孤立本征值。

## 5　定理 48　越过弱扭转频率后，精确恢复普通首项

设
$$
 \eta_*=\operatorname*{ess\,sup}_C\sqrt{mN_C/a_{w,C}}<\infty .
$$
$0\le\epsilon(\omega)\to0$，且
$\liminf_{\omega\downarrow0}\sqrt{\epsilon(\omega)}/\omega>\eta_*$，
允许比值趋于无穷大。那么任意 $\alpha>0$ 都有
$$
 \boxed{\qquad
 \lim_{\omega\downarrow0}
           \mathcal N_{+,\epsilon(\omega)}(\omega)/\omega^3
          =D_{\rm ac}.
 \qquad}\tag{256}
$$
本节不需不同链标记独立或精确幂次，只要背景比较、展开一致和 $\mathbb P(t=0)=0$ 成立。等号临界比值未包含在内。

**下界。** 固定任意小的常数 $\epsilon_0>0$，最终弱行能量较 $\epsilon_0$ 低。固定 $\epsilon_0$ 时第 XXVI 篇第 5 节给精确系数 $D_{\rm ac}(\epsilon_0)$。让 $\epsilon_0\to0$，强网和背景同一张量，按原平稳变分式对任意固定逼近场先去弱项，得 $W_{\epsilon_0}\to W_b$。张量在有限维收敛且背景正定，故下界为 $D_{\rm ac}$。

**上界。** 选固定 $\eta_1>\eta_*$，最终 $\epsilon\ge\eta_1^2\omega^2$。只需估计 $\epsilon=\eta_1^2\omega^2$。记
$$
 E_s=\|D_bv\|^2+\sum_C\|\mathcal A_t w_C+B_t Z_Cv\|^2,
 \qquad Y_C=\mathcal C_t w_C+D_t Z_Cv .
$$
按 (215)，$\|Zv\|^2+\sum_C\|\mathcal A_t w_C\|^2\le C E_s$。取 $0<\delta\ll1$ 固定，$\chi_\delta={\bf1}_{|t|\le\delta}$。在该批链中将 $w_C$ 正交分成沿 $V_C$ 的 $w_C^0$ 和垂直的 $w_C^\perp$。因 $|t|\,|w_C|\le C|\mathcal A_t w_C|$ 且 $\mathcal A_0$ 在垂直方向一致单射，
$$
 \sum_{|t|\le\delta}\left(|w_C^\perp|^2+
             |Y_C-\mathcal C_0 w_C^0|^2\right)\le C E_s,\quad
 \sum_{|t|>\delta}|w_C|^2\le C_\delta E_s .
$$
$\eta_1^2|\mathcal C_0 w_C^0|^2\ge(1+c)|w_C^0|^2$，$c>0$ 与 $\delta$ 无关。由有余量的平方不等式，在近奇异链上
$$
 \eta_1^2\|Y\|^2\ \ge\
 (1+c')\|\chi_\delta w\|^2-C E_s .
$$
对质量的交叉项 $2\langle R_0v,w\rangle$，近链部分用 $c'\|\chi_\delta w\|^2+C\|\chi_\delta R_0v\|^2$，远链部分用 $\xi\|v\|_e^2+C_{\delta,\xi} E_s$，$\xi>0$ 任意。因此任何全网 Rayleigh 商不超过 $\omega^2$ 的试向量都满足
$$
 (1-C_{\delta,\xi}\omega^2)E_s
 \le\omega^2\big((1+\xi)\|v\|_e^2+C\|\chi_\delta R_0v\|^2\big).
\tag{257}
$$
这里近链的常数 $C$ 不随 $\delta$ 或 $\xi$ 发散。

对整个低频空间，向 $v$ 投影单射。用 $E_s\ge\|D_bv\|^2$ 和极小极大原理，上界是背景在 (257) 新质量下的低频计数。先在每个固定 $\delta,\xi$ 下取体积和低频极限。新质量是有界的平稳点质量，背景正定及 (135) 不变。第 XX 篇给三支系数，只把总质量密度换成
$(1+\xi)\rho_m+O(\langle\sum_C{\bf1}_{|t_C|\le\delta}\rangle)$。
先送 $\delta\to0$，再送 $\xi\to0$，恰得上界。定理 48 证毕。

## 6　可以检验到什么程度

- 给定玻璃坐标，按强矩阵和候选弱行求固定端频率及其随弱行变化的斜率。第 XXVII 篇算得的背景顺应性，再用于 (244) 而无须另拟新的软化常数。
- 在单一链型、有普通构型密度和稳定背景时，比较多档弱力下的累计数随 $\sqrt\epsilon/\omega$ 的曲线。若频率比例严格越过全部扭转尺度，计算 (256) 的三支基线。对有限样品先检查背景是否有独立零模，及长波窗口里有多少声学态。
- (245) 的独立几何假设可被制备选择或空间相关破坏。若许多相邻链共同接近奇异，(254) 的非对角块未必低阶。若真实的非键作用、预应力或弱行同时作用于别处，必须重新设置能量。普通玻璃中非声学**密度**的四次方规律及其起因不能从本定理直接读取。
