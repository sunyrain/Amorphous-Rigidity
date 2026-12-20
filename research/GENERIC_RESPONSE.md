# 20% Ge 的三维独立改位，何时能从有限约束判定宏观承载

[统计固定的转变](../HIDDEN_TRANSITION.md) · [一般秩的收缩](INDEPENDENT_RANK.md) · [实际原子补片](MATCHED_PATCH.md) · [三维试场与绕行](THREED_MIX.md)

## 1　先给可以检验的预测

取匹配双胞 $Q=000000$ 与 $P=000100$。每个三维格点独立地以概率 $p$ 选 $P$，否则选 $Q$。成分始终为 20% Ge，平均配位始终为 2.4，改动限于每胞十颗 Se。$p$ 是**重排概率**。下文 $W_p$ 取实际仿射边带夹持、三维全松弛的线性强网能量，$E=\operatorname{sym}F$。

**定理 G1　独立改位的两段充分区间。** 在第 2 节的几何条件下，几乎必然有

$$
 \begin{aligned}
 0\le p\le 0.0082 &\ \Longrightarrow\quad W_p(F)=0\quad(\forall F),\\
 0.974\le p\le 1 &\ \Longrightarrow\quad W_p(F)\ge c|E|^2\quad(\forall F),\qquad c>0 .
 \end{aligned} \tag{G1}
$$

两个区间都允许每个位置带独立三维连续扰动，也可使用无非零 Bragg 峰的背景。保持 (G1) 的几何参数可一次选定。证明不预设均匀椭圆性或模量单调性。中段仍然很宽。不能把两个端点当作测出的相变位置。

**方法上推进了什么。** 软端允许一个补片中出现任意三次重排，兼用六个相互重叠的候选位置。硬端一次补片内可丢掉 14 次完整重排，部分边缘位置只计半次。即使留下大量表面零模，仍能证明相邻补片共享传力的刚体。第 4、5 节的判据也可脱离独立取样使用，只须另证对应坏点团具有足够快的半径尾界。

第 9 节把判据直接用到[三维独立替换定理 T1](THREED_MIX.md)原有的长链、短链模型。长链整组的充分区间由 $p\le1/902$ 和 $p\ge1-1/1258$ 扩大到 $p\le0.0042$ 和 $p\ge0.973$。在同一模型内，软端允许的激活概率扩大到约 3.8 倍，硬端允许的未激活概率扩大到约 34 倍。

**另有两项区别。** 第 7 节证明 Q/P 一般自由秩随 $p$ 严格增加且严格凹，全软区内也没有平台。第 8 节给出实际几何中的双向试验。把改位的十颗 Se 完全松弛，保留其余位置的速度，两种局部能量二次型互不可比。这个结果排除了逐处比较能量来推断单调性的理由。独立混合后宏观能量或其核是否单调，仍然开放。

## 2　几何和力学条件

固定一套共用的 Q/P 模板，按[定理 68 第 2 节](../HIDDEN_TRANSITION.md)由 2.75 Å 截断成键。采用无预应力的相对键长、全部键角的一阶变化平方和，行权具有固定正上下界，无额外扭转。要求相对位置留在足够小的邻域，保证每种局部星、内部簇和链的消元主元有统一界，见 [MATCHED_PATCH 第 2 至 4 节](MATCHED_PATCH.md)。下文以该文的 $S$ 表示 39 颗 Ge 的完整刚性簇，编号为 0。每微胞另有 34 个刚体。三向的实际提升均不识别。

设几何背景独立于化学选择，平稳遍历，原子位置到名义格点的偏差有一致有限上界。允许按登记周期再均匀随机化整体相位。可用 [THREED_MIX 式 (T1)](THREED_MIX.md) 的有界三维位置场。有限补片的一般位置要求可按以下任一路径实现。

1. 逐原子加独立同分布、具有三维密度、紧支撑、非零而充分小的末端扰动，独立于背景和化学选择。位移中心可从匹配双胞的原坐标开始。第 6 节说明无需把随机逆矩阵假设为一致有界。
2. 将[共同校准模板](../HIDDEN_TRANSITION.md)第 5.1 节的有限周期取得大于本稿涉及的所有补片，再把本稿所需的有限个一般秩条件一起加入非零子式表。每一候选接法使用的物理原子各有自己的坐标，单个补片内没有周期识别。由该节的浸没论证，仍可使全部子式同时非零，再取统一小邻域。这给出固定有限逆界。

第二条中的校准只说明可与纯接法的精确条件相容。改变独立参数 $p$ 通常改变混合物的两点统计。本稿没有假设一套固定混合模板在所有 $p$ 下仍命中二十项读数。无非零点峰的构造只要把胞心边际均匀化到整个登记单元即可。

## 3　有限图如何给出实际矩阵的秩

### 3.1　保留整个一般秩，允许钉住外面

将 [INDEPENDENT_RANK 第 2 节](INDEPENDENT_RANK.md) 的收缩用于三维有限提升。两个刚体之间带 $\ell$ 颗 Se 的外链给出 $c=(5-\ell)_+$ 份有编号的平行边。两种内部簇都能收缩。每个事件只把

$$
           (6_z,32_z),\quad(32_z,56_z)
$$

这两对的容量各由 1 升到 4。消元后的实际行方向可以一起变化。选择任意有限刚体集和整条短链。按全局参考点写刚体场 $x\mapsto a+\omega\times x$，每个刚体有六列。其有限矩阵的一般秩为

$$
 R(B)=\min_{\mathcal P}\{6(|V|-|\mathcal P|)+|\delta_B\mathcal P|\}.       \tag{G2}
$$

还允许把全部外端速度钉为零。此时先把这些外端合成一个根，(G2) 照用。

这里须处理分子铰链中同星共点的限制。具体证明是给选定的 Ge、所需内部桥和入选外链恢复原子键图。为确保每个 Ge 都有可唯一辨认的刚体场，在每个 Ge 上临时接三颗新点与它组成 $K_4$，只共享该 Ge。任给原星的刚体场即可按同一场补这三点。若外端需要固定，把所有外端簇中的 Ge 临时连成一个完全图，必要时补新点使其至少有三个顶点。原图中没有 Ge–Ge 直键，因此所得键图简单，最小度至少二。完全图中每条直键有五份容量，任选三个不同中心的星形树各用两次，每条直键至多使用四份，足以收缩。外端共用一个刚体场后，减去这个场等价于把外端置零，行秩不变。

由 [Katoh–Tanigawa 推论 6.8](https://arxiv.org/pdf/0902.0236#page=20) 对简单分子图的平方图秩公式及[链消元](../CHAIN_RIGIDITY.md)第 4 节，取完上述收缩后，除刚体的六列外，其余自由度的消元只贡献固定项。也可直接数核。原子图的零运动由各 Ge 星的刚体场和各链的延拓给出，所有入选外链均为短链，给定相容端部后内部速度唯一。各辅助完全图、内部刚性簇也都由其刚体场唯一确定。故剩余外链矩阵的秩正是 (G2)。这一步在任一实际候选有限图上单独成立，不要求两种接法的具体行空间嵌套。

### 3.2　整数秩证书的理由

独立边集等价于每个非空顶点集 $A$ 满足 $|B[A]|\le6(|A|-1)$。必要性由把 $A$ 并成一块的分割给出。充分性则把各块的界相加代入 (G2)。一个极小相关边集称为回路。它在自己的端点集 $A$ 上恰有 $6(|A|-1)+1$ 份边，删任一份后独立且满秩。因此回路上的全部刚体共享一个刚体场。

下方程序按顺序插入边。已接受边定向，每点可保留六个出边位置。要插入 $a,b$，从二者沿已定向的出边找空位，逆转路径，直至两点合有七个空位。在此情况下，任一包含 $a,b$ 的集合原有内部边数最多 $6|A|-7$，故可以插入。若找不到更多空位，两个起点共同可达的集合没有出边离开，空位至多六个。由原独立性，它恰好饱和，故必须拒绝新边。被拒绝边已在先前边的闭包中，以后也不会提高秩。最终拒绝数就是
$$
                   Z(B)=|B|-R(B).
$$
程序只用整数和集合，不对小奇异值作浮点判断。

## 4　软端，局部有自应力仍能消去一组指定残差

令 $U$ 为 [THREED_MIX 的 soft_set](threed_mix.py) 中的 3501 个刚体。取所有至少有一个端点属于 $U$ 的链。外端合成根。母网中保留 20984 份容量。会改变这些容量的实际格点集为 $X$，即两种可变外链有端点落入 $U$ 的原点集，共 120 点。

对每种非零增益 $g$ 的外链，写
$$
 q(g)_i=\max(-g_i,0),\qquad
 D=\bigcup_{g\ne0}\{q(g),q(g)+g\}.
$$
给出六个偏移
$$
 C=\{(0,1),(1,0),(1,2)\}\times\{1,2\}.
$$
在 $U$ 的所有相接行中标记起端位于 $q(g)+c$、增益为 $g\ne0$ 的链，其中 $c\in C$。称这组链为 $T$。它含 156 条链、504 份行，均不随激活改变。

**有限证书 G3。** 在 $X$ 中任意至多三处取 $P$，其余取 $Q$。所得相接图 $B$ 满足
$$
                Z(B)=Z(B\setminus T). \tag{G3}
$$
程序逐个核对 $\sum_{j=0}^3\binom{120}{j}=288101$ 种情形。也就是矩阵上
$\operatorname{rank} A-\operatorname{rank} A_{\setminus T}=504$。所以允许 $T$ 上的右端任意，而其他行右端保持零，总能用片内列精确解出。这个条件允许其他位置已经有行相关。

对一个格点 $n$，若六个位置 $n-c+X$ 中至少有一处含至多三个 $P$，就能在该平移的补片中消去所有以 $n+q(g)$ 为起端的非零增益行残差。不满足这一条件的称作化学坏点。存在统一逆界的情形下，以下只用化学坏点。随机几何下还要并入第 6 节的几何坏点。

将坏点按 $D-D$ 邻接。当坏点团的空间半径有指数尾时，取初始格点平移 $h_z=FLz$，每个坏点团 $J$ 上把 $\bigcup_{n\in J}(n+D)$ 中的 $h$ 同时改成 $FLz_J$，其中 $z_J$ 为团中字典序第一点。不同团的修改域不交。修正相对仿射场平稳且平方可积。每个刚体先取本格点的这一平移，无转动。所有零增益行天然满足。每个坏点负责的非零增益行两端已同速。好点用 (G3) 逐组消去各自负责的残差，其他行不受影响。每点至多收到有限多个一致有界的局部线性算子作用，故仍为平方可积修正。按实际短链、长链回代后所有强行精确为零。由[平稳试场公式 (T2)](THREED_MIX.md)，$W_p(F)=0$。

## 5　硬端，不必强求整个盒子都刚性

### 5.1　只需保证相邻盒子中的回路相交

在全 $P$ 的提升中选下方程序的有限集 $V$，只取两端在其中的链。共 7980 个刚体，47958 份行，$Z=90$。逐盒中心平移步长取 $(2,1,2)$，即粗格点 $n$ 对应微胞平移 $d(n)=(2n_1,n_2,2n_3)$。每盒内设置八组标记，每组只含七个 $S$，其位置为
$$
  A_o=o+\left(\{0,2\}^3\setminus\{(0,0,0)\}\right),\qquad
  o\in\{1,3\}\times\{1,2\}\times\{1,3\}.
$$

**有限证书 G4。** 任取一组 $A_o$，删掉其中任意四个 $S$ 及其全部相接行，余图独立。程序检查 $8\binom74=280$ 个删法。由此得到三点。

* 全 $P$ 图中的任一回路都必须经过每组七个 $S$ 中的至少四个。否则可以删四个未经过的 $S$，回路仍在。
* 把任意一些位置退回 $Q$，容量图只删边。其任一回路仍是原图中的回路，故同样经过至少四个。
* 凡两个粗格点的 $\ell^\infty$ 距离为 1，它们的盒子至少共用完整的一组七个 $S$。各取一个回路时，两个四元以上的子集必有交点。因而这两个回路共享至少一个完整刚性簇。

真正计入的可变原点共 288 处，位置为 $[0,7]\times[0,5]\times[1,6]$ 内整数点。第一坐标小于 7 时两条可变外链都计入，退回 $Q$ 至多损失六份相关性。第一坐标等于 7 时只计一条，损失至多三份。若分别有 $N_2,N_1$ 处退回 $Q$，则
$$
          2N_2+N_1<30\quad\Longrightarrow\quad
          Z\ge 90-3(2N_2+N_1)>0 .                        \tag{G4}
$$
这样的盒子必有回路。反面的事件定义为化学坏点。未把实际退回 $Q$ 的杆行当作 $P$ 行的子集，用的是两图各自的 (G2)。

### 5.2　为何这个数量条件给出六向刚度

在每个好盒子中，按固定顺序选第一条回路。由第 3.2 节，该回路把上面选中的完整星锁到共同刚体场。回路可能只用了某条链的部分容量，恢复整条链只加强秩。真实原子强行的能量控制这些指定星与一个共同刚体场的最小平方距离。事实上，将速度投到有限原子矩阵核上，核内所有这些星共享一个场，投影误差由最小正奇异值控制。作为比较对象可取整盒的实际约束，包括所需星、合并用的内部链及入选外链。未入选的边界原子仍能自由松弛。

把选中回路上一颗指定的 Ge 星拟合场外推到 $L d(n)$，记所得平移和转动为 $u_n,\Omega_n$。相邻好盒共享完整星，故
$$
 |\Omega_n-\Omega_m|+
 |u_m-u_n-\Omega_n L(d(m)-d(n))|
 \le C(\rho_n+\rho_m),
$$
其中 $\rho$ 为盒内能量平方根。各强行重叠次数有界。若最近邻坏点团有指数半径尾，[THREED_MIX 第 6.3 节](THREED_MIX.md)的绕行证明逐字适用于这个矩形粗格，杠杆长度至多增一倍。将每个填充坏团按外部代表点的拟合刚体场延拓，再取三向最近邻差的平均，得
$$
 \big|(F-\mathbb E\widetilde\Omega_0)Ld(e_i)\big|
        \le C'(\mathbb E\mathcal E_0)^{1/2},\quad i=1,2,3 .
$$
右边以每微胞的实际能量计，常数吸收每粗格的微胞数。三列张成空间，平均转动反对称，故 $|E|^2\le C''\mathbb E\mathcal E_0$。若需保持单位格平移协变，可给粗格独立均匀取四种相位之一，或对这四相位平均。仿射加平稳试场的下确界给出 (G1) 的正下界。

## 6　重叠补片的概率怎样算

### 6.1　从坏点团抽出互不重叠的化学检验

记连接坏点的差集为 $G$。软端用 $D-D$，硬端用六个最近邻步。每次化学检验读取 $K$ 内的独立选择，软端 $K=\bigcup_{c\in C}(X-c)$，硬端为第 5 节的 288 个位置。用各自的格点单位定义
$$
 Z_*=\{v:(K+d(v))\cap K\ne\varnothing\},\qquad
 B_*=(Z_*+G)\setminus Z_* .
$$
这里软端 $d(v)=v$，硬端 $d$ 见第 5 节。注意 $Z_*$ 与秩的相关数 $Z$ 是两个量。

先从一个坏点开始。沿同一个坏点团逐步扩张，只选尚未被已选点的 $Z_*$ 邻域盖住的坏点，并要求它与已覆盖的团中某点有一步 $G$ 邻接。只要还没有盖住整团，总能在一条出界路上取到这样的点。新点与某个已选点之差在 $B_*$，所有选中点的化学输入两两不交。要控制半径至 $r$ 的事件，只需对从起点走到该半径的一条有限坏路做这个操作。

若原团很长，抽出的点在 $B_*$ 图中连通，且仍能跨越原距离减去一次 $Z_*$ 的半径。在这些点的诱导图上走一条最短路。连续两步 $a,b\in B_*$ 满足
$$
 a+b\notin Z_*\cup B_*.
$$
落在 $Z_*$ 与输入不交矛盾，落在 $B_*$ 则可以缩短。令 $M_{ab}$ 为此条件的指示函数，$w=M^6\mathbf1$。下方整数程序验证

| 判据 | $|K|$ | $|Z_*|$ | $|B_*|$ | $Mw<bw$ 中的 $b$ |
|---|---:|---:|---:|---:|
| 软端 | 234 | 1485 | 892 | 659 |
| 硬端 | 288 | 385 | 334 | 237 |

两种情形均有 $w>0$。所以候选路径数至多按某个严格小于 $b$ 的底数增长。求概率时只对输入两两不交的候选路求和。若每点化学坏概率为 $q$，长度为 $j$ 的这种路全部化学坏的概率为 $q^{j+1}$。因此 $bq<1$ 足以得到指数半径尾。这里不曾把相邻补片的成败误作独立。

### 6.2　两个精确概率

软端以 $p=41/5000$ 计算。对每个 $x\in K$，记录它落入六个候选窗口的哪几处。相同记录的格点合成一组。用六个从 0 到 4 的计数器记录各窗口激活数，超过 4 截到 4。逐组用二项分布卷积，最后六个数全为 4 的概率为
$$
 q_-=0.0014286934647\ldots,\qquad 659q_-<0.942 .
$$
硬端以 $1-p=13/500$ 计算。$N_2,N_1$ 独立，分别有 252、36 次机会，单次退回概率为 $13/500$。故
$$
 q_+=\Pr(2N_2+N_1\ge30)=0.0038648317346\ldots,\qquad
 237q_+<0.916 .
$$
代码以未约分整数分子、分母验证所需的严格不等式。各坏事件在相应的稀有标记增加时单调，故端点验证适用于整段。这里用到的是坏事件的单调性。

### 6.3　随机坐标造成的近退化

在第 2 节第一种几何下，固定有限化学图后，所需一般秩几乎必然成立。软端取满足指定行右端的最小范数解算子，硬端取控制指定刚性星所需的有限常数。对这些常数设充分大的门限。软端可要求所有被使用的候选都合格，硬端只要求选定回路的控制合格。若坐标不合格，把该点一并列为坏点。

给定所有化学选择和末端扰动之外的背景，门限失效的条件概率可统一压到任意 $\delta>0$。理由是只需有限组矩阵，坐标中心的相对差取值在紧集内。若统一性失效，取门限趋于无穷而失效率不降的收敛中心子列。在极限中心加同一份独立末端扰动后，所需一般秩几乎处处达到最大。对几乎每份扰动，非零子式在足够靠后的子列上保持非零，逆界有限。由有界收敛得到矛盾。固定的非零扰动尺度不能在这个论证中同时趋于零。

各点读取的实际原子坐标集合有固定有限直径。任取 $j$ 个不同检验点，可从中抽出至少 $j/C_*$ 个末端扰动输入互不相交的点，其中 $C_*$ 为固定整数。故给定背景和化学后，这 $j$ 点的几何失效概率至多 $\delta^{j/C_*}$。对一条已抽出的路径，按哪些点归入几何失效、哪些归入化学失效求和。即使两类失效互相依赖，总概率仍至多
$$
          (q+\delta^{1/C_*})^{\#\text{路径点}} .
$$
第 6.2 节有严格余量，先定足够小的 $\delta$ 再定有限门限即可。结合第 4、5 节完成 (G1)。

## 7　独立混合的一般秩没有平台

记 $\rho(p)$ 为自由大窗的极限秩，**按每 380 颗原子的微胞计**。在逐原子独立连续末端扰动下有

$$
 \boxed{
 \begin{gathered}
 \rho(0)=1110,\quad \rho(1)=1113,\\
 1110+3p<\rho(p)<1110+\min(6p,3)\qquad(0<p<1).
 \end{gathered}}                                             \tag{G5}
$$
$\rho$ 严格增加、严格凹，Lipschitz 常数至多 6。

**证明。** 在边长 $N$ 的格点环面上只闭合抽象图，每个原子仍有自己的坐标和三列速度。[一般秩公式 (I3)](INDEPENDENT_RANK.md) 给出每胞秩为 $903+R(B)/N^3$。闭合引入的改行数为面积阶，极限等于自由大窗的秩密度。取期望时可用有界收敛。按 (G2)，$R$ 对可变边集次模，每处的边际增秩在 0 至 6 之间。独立伯努利取样后的期望对 $p$ 的一阶导数是各处平均边际之和，二阶导数是各有序不同位置对的平均混合差之和。故归一后的一阶导数在 $[0,6]$，二阶导数非正。

纯 $Q$ 的每份外行有紧支撑右逆，故每胞外秩是 207。纯 $P$ 用 [MATCHED_PATCH 的 hard_set](matched_patch.py) 的全部平移。每种保留的刚体编号都出现，重叠的 $S$ 锁住它们的共同刚体场。剩下的 7、50 两类各有恰六份接向该场的外边，互不相接，按 (G2) 每颗各补六维秩。于是每胞外秩极限为 210。

严格凹性需要额外证据。固定[厚环证明 (I5)](INDEPENDENT_RANK.md)中的一个有限环，只设一个远门。先关远门时开近门的增秩，比先开远门时至少大 5。把两扇门逐格打开，按两个顺序作望远镜求和，得至少一对不同格点的条件二阶差严格为负，且至多 $-1$。固定这个有限图案及周围足够厚的一圈 $Q$。由[局部可加性 (C3)](RANK_COMPENSATION.md)，圈外任意选择都不改变这个差。可在充分大环面上放正密度的互不重叠副本。对任意闭子区间 $I\subset(0,1)$，每份指定图案的概率在 $I$ 上有共同正下界，其余二阶差全部非正。所以归一化期望的二阶导数在 $I$ 上小于一个固定负数。把由此得到的严格弦差传给极限，就证明了严格凹性。没有假设极限二次可微。

非减和严格凹合在一起推出严格增加。结合端点与斜率界即得 (G5)。例如达到两端秩中值 $1111.5$ 的概率唯一且在 $(1/4,1/2)$ 中。中值只刻画秩曲线。按照 (G1)，同样全软的区间内秩已严格上升，硬区仍在上升。每个 $0<p<1$ 都同时具有额外依赖行密度 $1110+6p-\rho(p)>0$ 和未饱和的外部自由度密度 $1113-\rho(p)>0$。若用每原子口径，以上各式均除以 380。

## 8　真实几何下的局部能量不能逐处比较

固定一次交换外所有原子速度，只对十颗改位 Se 的速度取最小。两种接法中所有没有受到影响的行贡献相同。给出两组边界速度即可检验剩余二次型的序关系。

在匹配双胞的[高精度坐标](data/spatial/matched_center.json)中，6 到 32 的原子链分别为

* $Q$ 的 $6,151,152,153,154,32$。
* $P$ 的 $6,242,32$。

把 6 的三个共同邻居 149、155、156 赋予绕过 6 的轴 $d$ 的微转动速度，其他所有未改位原子取零速度。6 的位置本身不动。四个共同点唯一确定 6 星的刚体场，32 及另几个受影响的 Ge 星由各自不变臂固定。其余三条改变的链均可取零运动。

令 $d_Q=x_{151}^{Q}-x_6$、$d_P=x_{242}^{P}-x_6$。用 $d_Q$ 时，旧链只需绕第一个键作相对转动，新增部分的最小代价在 $Q$ 上为零。用 $d_P$ 时同理在 $P$ 上为零。交换两种轴后，另一条链均不能满足零代价。下表给出 [axis_block](matched_patch.py) 对端部相对转动的逐行值，按程序的符号取模 $1000003$。

| 给定的轴 | $Q$ 链 | $P$ 链 |
|---|---|---|
| $d_Q$ | 0 | 277563，555326，415370，80294 |
| $d_P$ | 10606 | 0，0，0，0 |

零项由绕首键的解析构造保证。非零项为有理数非零证书。两条严格比较在充分小的坐标扰动后均保持，只须按实际位置更新轴。原始强行权重可任取固定正数。

因此即使十个可动原子的所有自由度都得到松弛，局部响应也存在两个方向相反的严格差。这给出了有限实验或模拟边界上的可测量区别。若直接复用长链接法 0 与 2 之间的逐项能量比较，会在此处失败。把全部未改位原子一并放开，再取三维独立混合与宏观极限后，能否恢复某种单调性，本证明仍未判定。

## 9　直接收紧长链和短链的独立改位界

这里切回 [THREED_MIX](THREED_MIX.md) 的原始三维模型，沿用其 $p,r,s$。长链接法 2 有三个开关，短链有两个。整组时每个格点以概率 $p$ 同时激活全部开关。逐处时每个格点的各开关也相互独立，每个以概率 $p$ 激活。以下几何取该文 (T1) 的非零、充分小、逐原子独立连续末端扰动，适用第 6.3 节。选定后整段概率可共用同一背景。

**定理 G6。** 下表用每个开关的激活概率 $p$ 表示。短链的软端沿用 T1，其余各项在原路径上收紧。

| 真实接法 | 取样 | 全软的充分条件 | 六向正定的充分条件 |
|---|---|---|---|
| 0 ↔ 2 的长链 | 整组 | $p\le 0.0042$ | $p\ge 0.973$ |
| 0 ↔ 2 的长链 | 逐处 | $1-(1-p)^3\le 0.0042$ | $p\ge 0.963$ |
| 短链 | 整组 | $p\le 1/758$ | $p\ge 0.984$ |
| 短链 | 逐处 | $1-(1-p)^2\le 1/758$ | $p\ge 0.975$ |

长链保持所有新 Ge、只在 1 和 2 之间切换的同成分版本，按 [T7](THREED_MIX.md) 仍有完全相同的能量核，故同一行结论也成立。长链路径已有核单调性，因而每个方向的转变概率必落入相应的两界之间。短链没有用这个额外性质。

### 9.1　长链消元，各处只增两份边

每个激活的新 Ge 只通过两个单 Se 桥对旧刚体施加非平凡限制，每桥容量 4。对一个固定的旧顶点分割，若两个端点已经同块，新顶点归入该块最优。若端点分开，新顶点单列最优，因为它贡献八份跨边并省去六份合并代价。代入 (G2)，新顶点贡献固定秩 6，再给两端之间加两份边。原子侧给定相容端部后，新星场唯一。两条桥的八份限制对新星六列满列秩也可由合并两旧端为根得到。程序另外以名义坐标核对每组八行对新星六列的模秩均为 6，因此新星回代在充分小的局部几何邻域内有统一界。因此在旧刚体列上留下两行。保留所有被使用的臂和新星以恢复真实能量。

以事件所在格点为原点，两端依次为

| 事件 | 端点一 | 端点二 |
|---|---|---|
| 117 | $0_{(0,0,-1)}$ | $0_{(0,1,-1)}$ |
| 252 | $0_{(1,0,0)}$ | $7_{(1,0,0)}$ |
| 366 | $50_{(0,0,0)}$ | $0_{(0,1,-1)}$ |

缩减前后均使用体速度与实际提升。只将容量秩和有限核判据转交给图，不用虚设的平行弹簧代替真实原子能量。

### 9.2　长链软端

第 4 节的 $U,D$ 不变。新边触及 $U$ 的实际事件原点共 145 个。把 $T$ 的选法也用于激活的新边，包含非零增益的 117、366。分两次检查 (G3)。

* 用第 4 节的六个偏移 $C$，查任意至多两个格点整组激活，共 10586 种。
* 单用偏移 $(1,1,2)$，查任意至多三个格点整组激活，共 508226 种。

被选中的全部行对其余行的增秩等于选中行数。逐处取样只是再删除未激活项，该性质由 (G2) 的次模性保留。用至少一个开关激活的格点计数，坏点须同时满足前六个窗口各有至少三个占据点，最后一个至少四个。第 6 节的整数卷积中，七个计数器分别封顶于 $3,3,3,3,3,3,4$。所得 $|K|=276$、$|Z_*|=1771$、$|B_*|=992$、$b=736$，在 $r=0.0042$ 时 $bq<0.917$，故全软。

### 9.3　传递刚性所需的共用回路

在下两种硬端检验中，均先找到一个中央标记组，使全激活图的任意两个回路都共享一个 $S$。实际图只取没有失去的全激活行对应的容量子图，保留旧链时多出的行可舍弃。故所有剩余回路仍两两相交。把这些回路涉及的全部刚体合称为 $J$。它们具有一个共同刚体场。若删去一组标记 $A$ 后全激活图的 $Z$ 小于实际保留子图的 $Z$，则 $J$ 必须与 $A$ 相交。否则被删的顶点都没有碰到任何剩余回路，删去其相接边不会降低保留子图的 $Z$，与余图的相关数上界矛盾。

**长链。** 取程序中的 $(8,7,6)$ 盒子，步长 $(2,1,1)$，8190 个顶点，49231 份行，$Z=100$。设
$
 A_o=o+(\{0,2\}^3\setminus\{0\}),\qquad
 o\in\{1,3\}\times\{1,2\}\times\{1,2\}.
$
按字典序列八组，在每组删任意四个 $S$ 后，$Z$ 的最大值依次为 $0,8,0,4,0,4,0,4$。第一组保证回路两两相交。总共少激活至多 45 个入选事件时，相关数至少 $100-90=10>8$。所以 $J$ 经过每组至少四个标记。邻盒共用一组，故可以应用第 5.2 节。

按每处事件计，785 个开关可能损失，每次最多两份相关性。按每格整组计，分别有 210、42、71 个格点影响三、二、一个开关。坏事件为入选开关中至少 46 个没有激活。两种取样都可用同一个格点冲突集，有 $|Z_*|=987$、$|B_*|=604$、$b=438$。整组 $1-p=0.027$ 时 $bq<0.946$，逐处 $1-p=0.037$ 时 $bq<0.799$。

**短链。** 取程序中的 $(4,4,4)$ 盒子，步长均为 1。1228 个顶点，7443 份行，$Z=81$。中央组 $A=\{1,2\}^3$ 有八个 $S$。删其中任意四个后 $Z=0$，故任意两个回路各至少经过五个标记，必相交。删任意两个后 $Z\le25$。只要保留的 $Z>25$，$J$ 就经过至少七个中央标记。

绕行证明只需要比较最近邻与同一单位方格的对角点。确实，[T1 第 6.3 节](THREED_MIX.md)把单位方格上的两条割边相连，所对应的外端点都在同一方格内。沿有界路径累加时没有用到三个坐标同时变化的体对角步。最近邻两盒的中央组共有四个位置，故两个 $J$ 必交。对方格对角步 $d$，令 $B=A+d$。两组共有两个位置。若两个 $J$ 不交，只可能左盒漏掉其中的 $x$，右盒漏掉另一个 $y$。这迫使左盒避开 $B\setminus\{y\}$，右盒避开 $A\setminus\{x\}$。这两组均在对方盒子内。逐一核对六种无向方格对角和两种漏法，左图删第一组、右图删第二组后，两个 $Z$ 的较小者最多为 20，与两边实际都大于 25 矛盾。

剩下计算缺失开关的代价。某个新 Ge 在盒内有 $j$ 份相接边。没有激活它时删去这个新顶点，至多损失 $(j-6)_+$ 份相关性。因为恢复它至少增秩 $\min(6,j)$，可把这么多相接份额加入旧独立集，按稀疏性检查含新点的集合即可。两个开关间无新点对新点的边，故逐个删除的界可相加。旧接法重新出现的外链能加强约束，证明中允许不用它们。

损失上界不超过 54 即保证 $Z\ge27$。整组取样时，各损失上界 $18,10,6,2$ 分别出现 $27,9,9,12$ 次。逐处取样时，各上界 $10,8,6,2$ 分别出现 $36,27,9,12$ 次。把化学输入包在整个四格立方体内，有 $|Z_*|=343$、$|B_*|=294$、$b=209$。整组 $1-p=0.016$ 时 $bq<0.958$，逐处 $1-p=0.025$ 时 $bq<0.892$。第 6.3 节和绕行估计完成证明。

以上都是无预应力、无额外扭转的理想强网结论。没有求出任一模型的精确刚性临界概率。


## 10　整数复核

在项目根目录运行下面的命令。它读取本页后面的程序，仅在系统临时目录编译一个 C++17 整数检查器，结束时清除。其余部分只需 Python 标准库与已有项目源文件。复核对象为 (G3)、(G4)、(G6)、路径计数、精确概率界及两次试运动。连续极限和一般秩结论来自前面的证明。

~~~sh
python3 -B - <<'PY'
from pathlib import Path
s=Path('research/GENERIC_RESPONSE.md').read_text()
exec(s.split('~~~python\n',1)[1].split('\n~~~',1)[0])
PY
~~~

~~~python
from collections import Counter, defaultdict
from itertools import combinations, product
from math import comb
from pathlib import Path
import subprocess, tempfile
from research import matched_patch as mp

add,sub = mp.c.add,mp.t.minus
source = r"""#include <array>
#include <cassert>
#include <iostream>
#include <vector>
using namespace std;
struct Edge {int a,b,c;};
using Graph=vector<Edge>;
Graph readgraph(){
    int m; cin>>m; Graph e(m);
    for(auto &a:e) cin>>a.a>>a.b>>a.c;
    return e;
}
struct Rank {
    vector<array<int,6>> out;
    vector<int> deg,par,slot,seen,q;
    int stamp=0,loss=0;
    Rank(int n):out(n),deg(n),par(n),slot(n),seen(n),q(n){}
    bool augment(int a,int b){
        seen[a]=seen[b]=++stamp;
        int k=2; q[0]=a; q[1]=b;
        for(int i=0;i<k;++i){
            int u=q[i];
            for(int j=0;j<deg[u];++j){
                int v=out[u][j];
                if(seen[v]==stamp) continue;
                seen[v]=stamp; par[v]=u; slot[v]=j;
                if(deg[v]==6){q[k++]=v;continue;}
                while(v!=a && v!=b){
                    int w=par[v];
                    out[v][deg[v]++]=w;
                    out[w][slot[v]]=out[w][--deg[w]];
                    v=w;
                }
                return true;
            }
        }
        return false;
    }
    void add(Edge e){
        int a=e.a,b=e.b; assert(a!=b);
        for(int c=e.c;c>0;--c){
            while(deg[a]+deg[b]>5){
                if(!augment(a,b)){loss+=c;return;}
            }
            if(deg[a]>deg[b]) swap(a,b);
            out[a][deg[a]++]=b;
        }
    }
    void append(const Graph& g){for(auto e:g)add(e);}
};
int main(){
    ios::sync_with_stdio(false); cin.tie(nullptr);
    int n,m; cin>>n;
    Rank r(n); r.append(readgraph());
    Rank s=r; s.append(readgraph()); assert(s.loss==0);
    cin>>m; vector<Graph> extra(m),chosen(m);
    for(int i=0;i<m;++i){extra[i]=readgraph();chosen[i]=readgraph();}
    int tests=0;
    auto check=[&](auto &&check,Rank& a,Rank& b,int start,int left)->void{
        ++tests; assert(a.loss==b.loss);
        if(!left)return;
        for(int j=start;j<m;++j){
            Rank x=a,y=b;
            x.append(extra[j]); y.append(extra[j]);y.append(chosen[j]);
            check(check,x,y,j+1,left-1);
        }
    };
    int depth;cin>>depth;check(check,r,s,0,depth);
    cout<<tests<<endl;
    cin>>n; Graph g=readgraph(); cin>>m;
    for(int j=0;j<m;++j){
        int len;cin>>len;vector<bool> omit(n);
        for(int i=0,t;i<len;++i){cin>>t;omit[t]=true;}
        Rank u(n);
        for(auto e:g)if(!omit[e.a]&&!omit[e.b])u.add(e);
        cout<<u.loss<<" ";
    }
    assert(cin);cout<<endl;
}"""

def links(code):
    return [(i,j,g,len(t)) for i,j,g,t in mp.local_check(code)[1]]

def enc(g):
    return f"{len(g)}\n"+''.join(f"{i} {j} {c}\n" for i,j,c in g)

def soft():
    U=mp.t.soft_set()
    V={v:i+1 for i,v in enumerate(sorted(U))}
    A={i:{z for z,j in U if j==i} for i in mp.m.BODIES}
    Q=[]; T=[]; X=defaultdict(list); D=set()
    C=[(i,j,k) for i,j in ((0,1),(1,0),(1,2)) for k in (1,2)]
    for i,j,g,c in links(mp.Q):
        q=tuple(max(-x,0) for x in g)
        if any(g):D.update((q,add(q,g)))
        target={add(q,b) for b in C} if any(g) else set()
        sites=A[i]|{sub(z,g) for z in A[j]}
        assert target<=sites
        for z in sorted(sites):
            a=V.get((z,i),0); b=V.get((add(z,g),j),0)
            (T if z in target else Q).append((a,b,c))
            if (i,j) in ((6,32),(32,56)):
                assert not any(g)
                X[z].append((a,b,3))
    print('soft',len(V),sum(c for _,_,c in Q+T),len(T),sum(c for _,_,c in T),len(X))
    assert (len(V),len(X),len(T))==(3501,120,156)
    data=str(len(V)+1)+'\n'+enc(Q)+enc(T)+str(len(X))+'\n'
    data+=''.join(enc(X[z])+enc([]) for z in sorted(X))
    return data+'3\n',C,X,D

def hard():
    S={}
    for i in sorted(mp.m.BODIES-{7,50}):
        x,y,z=range(7),range(5),range(1,7)
        if i==0:x,y,z=range(8),range(6),range(7)
        if i in (3,8,9,13,28,37,42,56,60):y=range(6)
        if i in (6,15,24,32,33,47):x,y=range(8),range(6)
        if i==23:y=range(1,6)
        if i==57:x=range(-1,6)
        if i==58:x,y=range(-1,7),range(6)
        S[i]=set(product(x,y,z))
    V={v:n for n,v in enumerate((z,i) for i in S for z in sorted(S[i]))}
    E=[]; costs=Counter()
    for i,j,g,c in links(mp.P):
        if i not in S or j not in S: continue
        for z in sorted(S[i]):
            w=add(z,g)
            if w in S[j]:
                E.append((V[z,i],V[w,j],c))
                if (i,j) in ((6,32),(32,56)):
                    assert not any(g)
                    costs[z]+=1
    assert Counter(costs.values())=={2:252,1:36}
    M=set()
    for o in product((1,3),(1,2),(1,3)):
        R=[V[add(o,t),0] for t in product((0,2),repeat=3) if any(t)]
        M.update(combinations(R,4))
    print('hard',len(V),sum(c for _,_,c in E),len(M))
    data=str(len(V))+'\n'+enc(E)+str(len(M)+1)+'\n0\n'
    data+=''.join('4 '+' '.join(map(str,t))+'\n' for t in sorted(M))
    return data,len(M)

def long_soft(C,depth):
    U=mp.t.soft_set()
    V={v:i+1 for i,v in enumerate(sorted(U))}
    A={i:{z for z,j in U if j==i} for i in mp.m.BODIES}
    Q=[]; T=[]; X=defaultdict(lambda:[[],[]]); D=set()
    for i,j,g,c,h in [(*e,None) for e in links(mp.Q)]+long_links():
        q=tuple(max(-x,0) for x in g)
        if any(g):D.update((q,add(q,g)))
        target={add(q,b) for b in C} if any(g) else set()
        sites=A[i]|{sub(z,g) for z in A[j]}
        assert target<=sites
        for z in sorted(sites):
            a=V.get((z,i),0); b=V.get((add(z,g),j),0)
            if h is None: selected=T if z in target else Q
            else:selected=X[add(z,h)][int(z in target)]
            selected.append((a,b,c))
    assert len(X)==145
    data=str(len(V)+1)+'\n'+enc(Q)+enc(T)+str(len(X))+'\n'
    data+=''.join(enc(X[z][0])+enc(X[z][1]) for z in sorted(X))
    return data+str(depth)+'\n',X,D

def rank_checks(jobs):
    with tempfile.TemporaryDirectory() as d:
        exe=str(Path(d)/'rank')
        subprocess.run(['c++','-O3','-std=c++17','-x','c++','-','-o',exe],
                       input=source,text=True,check=True)
        for L,H,n,verify in jobs:
            out=subprocess.check_output([exe],input=L+H,text=True)
            tests,surplus,*loss=map(int,out.split())
            assert tests==n
            print('soft tests',tests)
            verify(surplus,loss)

def path(Z,G,b):
    B={add(x,y) for x in Z for y in G}-Z
    V=Z|B
    A=[[j for j,y in enumerate(B) if add(x,y) not in V] for x in B]
    w=[1]*len(B)
    for _ in range(6):w=[sum(w[k] for k in a) for a in A]
    assert min(w)>0
    assert all(sum(w[k] for k in a)<b*u for a,u in zip(A,w))
    print('path',len(Z),len(B),b)

def tail(C,X,D,caps,rate,a,b):
    K=defaultdict(int)
    for j,q in enumerate(C):
        for x in X:K[sub(x,q)]|=1<<j
    Z={sub(x,y) for x in K for y in K}
    path(Z,{sub(a,b) for a in D for b in D},rate)
    T={(0,)*len(C):1}
    for mask,n in Counter(K.values()).items():
        h=[comb(n,j)*a**j*(b-a)**(n-j) for j in range(min(n,3)+1)]
        if n>=4:h.append(b**n-sum(h))
        R=defaultdict(int)
        for state,num in T.items():
            for j,p in enumerate(h):
                y=tuple(min(caps[i],x+j*((mask>>i)&1)) for i,x in enumerate(state))
                R[y]+=num*p
        T=R
    nom,den=T[caps],b**len(K)
    assert sum(T.values())==den and rate*nom<den
    print('soft probability',len(K),nom/den,rate*nom/den)

def hardprob():
    Z=set(product(range(-3,4),range(-5,6),range(-2,3)))
    path(Z,mp.t.NEIGHBOURS,237)
    a,b=13,500
    def pr(n,j):return comb(n,j)*a**j*(b-a)**(n-j)
    num=sum(pr(252,i)*pr(36,j) for i in range(253) for j in range(37)
            if 2*i+j>=30)
    assert 237*num<b**288
    print('hard probability',num/b**288,237*num/b**288)

def motion(code):
    C,_,neighbours,paths=mp.data(code)
    for i in (6,22,30,32,45,55,56):
        x=mp.lr.point(C,(i,(0,0,0)))
        old=[sub(mp.lr.point(C,w),x) for w in neighbours[i] if w[0] not in mp.MOVED]
        assert len(old)>=2 and any(mp.m.cross(old[0],old[1]))
    p=next(q for q in paths if q[0][0]==6 and q[-1][0]==32)
    x,y=(mp.lr.point(C,w) for w in p[:2])
    return sub(y,x),mp.axis_block(p,C,mp.t.P)

def witness():
    for code in (mp.Q,mp.P):
        w=motion(code)[0]
        for test in (mp.Q,mp.P):
            v=[sum(r.get(i+3,0)*w[i] for i in range(3))%mp.t.P
               for r in motion(test)[1]]
            print('motion',code,test,v)
            assert any(v)==(test!=code)

def extension(long):
    mode=mp.t.LONG if long else mp.t.SHORT
    a,b,c=(8,7,6) if long else (4,4,4)
    S={}
    if long:
        ends=long_links()
        edges=[(*e,None) for e in links(mp.Q)]+ends
        bodies=mp.m.BODIES
    else:
        edges=[(u,v,g,7-len(x),None) for u,v,g,_,_,x in mp.m.links(mode)]
        bodies=(mp.m.BODIES|{126,146})-{7,50}
    for i in sorted(bodies):
        x,y,z=range(a-1),range(b-1),range(1,c)
        if i==0:x,y,z=range(a),range(b),range(c)
        if i in (3,6,8,9,13,15,28,32,42,126):y=range(b)
        if i==7:x,y=range(1,a),range(b)
        if i==23:y=range(1,b)
        if i in (24,33,47):x,y=range(a),range(b)
        if i==57:x=range(-1,a-2)
        if i==58:x,y=range(-1,a-1),range(b)
        if long and i in (50,59):z=range(1,c+1)
        if not long:
            if i in (5,146):x,z=range(a),range(c)
            if i==25:x=range(a)
            if i==57:x,z=range(-1,a-1),range(c)
        S[i]=set(product(x,y,z))
    V={v:n for n,v in enumerate((z,i) for i in S for z in sorted(S[i]))}
    E=[]; costs=Counter(); deg=Counter()
    for i,j,g,k,h in edges:
        if i not in S or j not in S:continue
        for z in sorted(S[i]):
            w=add(z,g)
            if w in S[j]:
                E.append((V[z,i],V[w,j],k))
                if h is not None:costs[add(z,h)]+=1
                if j in (126,146):deg[w,j]+=k
    if long:
        assert Counter(costs.values())=={3:210,2:42,1:71}
        loss_dist(Counter(costs.values()),46,27,1000,438)
        loss_dist({1:sum(costs.values())},46,37,1000,438)
        D={sub(x,y) for x in costs for y in costs}
        Z={(i//2,j,k) for i,j,k in D if i%2==0}
        path(Z,mp.t.NEIGHBOURS,438)
    else:
        single=Counter()
        for (w,j),k in deg.items():
            if k>6:
                costs[w]+=k-6
                single[k-6]+=1
        assert Counter(costs.values())=={18:27,10:9,6:9,2:12}
        assert single=={10:36,8:27,6:9,2:12}
        loss_dist(Counter(costs.values()),55,16,1000,209)
        loss_dist(single,55,25,1000,209)
        path(set(product(range(-3,4),repeat=3)),mp.t.NEIGHBOURS,209)
    def label(A):return tuple(sorted(V[z,0] for z in A))
    if long:
        bygroup=[]
        for o in product((1,3),(1,2),(1,2)):
            A=[add(o,t) for t in product((0,2),repeat=3) if any(t)]
            bygroup.append([label(u) for u in combinations(A,4)])
        M=[t for G in bygroup for t in G]
    else:
        A=set(product((1,2),repeat=3))
        pairs=[label(t) for t in combinations(sorted(A),2)]
        quads=[label(t) for t in combinations(sorted(A),4)]
        opp=[]
        for d in product(range(-1,2),repeat=3):
            if d<=(0,0,0) or sum(map(abs,d))!=2:continue
            B={add(x,d) for x in A}
            common=A & B
            assert len(common)==2
            for x in common:
                y,=common-{x}
                opp.append((label(B-{y}),label({sub(z,d) for z in A-{x}})))
        M=pairs+quads+sorted({v for t in opp for v in t})
    print(mode,len(V),sum(k for i,j,k in E),len(M))
    def verify(z,v):
        J=dict(zip(M,v))
        assert len(M)==len(v)
        if long:
            d=[max(J[t] for t in G) for G in bygroup]
            print('long',z,d)
            assert z==100 and min(d)==0 and max(d)==8
        else:
            d=[max(J[t] for t in A) for A in (pairs,quads)]
            oppmax=max(min(J[a],J[b]) for a,b in opp)
            print('short',z,d,oppmax)
            assert z==81 and d==[25,0] and oppmax==20
    data=str(len(V))+'\n'+enc(E)+str(len(M)+1)+'\n0\n'
    data+=''.join(str(len(t))+' '+' '.join(map(str,t))+'\n' for t in M)
    return data,verify

def long_links():
    assert Counter(links(mp.Q))==Counter((i,j,g,7-len(x))
        for i,j,g,a,b,x in mp.m.links(mp.t.BASE))
    out=[]
    for w in mp.t.ACTIVE[mp.t.LONG]:
        (z,i),(t,j)=sorted(mp.t.event_ends(mp.t.LONG,w))
        out.append((i,j,sub(t,z),2,mp.c.neg(z)))
    return out

def loss_dist(G,level,a,b,rate):
    v=[1]+[0]*level
    for c,n in G.items():
        for _ in range(n):
            y=[0]*(level+1)
            for i,x in enumerate(v):
                y[i]+=x*(b-a)
                y[min(i+c,level)]+=x*a
            v=y
    assert rate*v[-1]<sum(v)
    print('weighted',G,level,a/b,rate*v[-1]/sum(v))

def chemistry():
    assert Counter(links(mp.P))-Counter(links(mp.Q))==Counter({
        (6,32,(0,0,0),4):1,(32,56,(0,0,0),4):1})
    assert Counter(links(mp.Q))-Counter(links(mp.P))==Counter({
        (6,32,(0,0,0),1):1,(32,56,(0,0,0),1):1})
    for mode in (mp.t.LONG,mp.t.SHORT):
        all_old=set(mp.m.links(mp.t.BASE))
        current=set(all_old)
        for w in mp.t.ACTIVE[mode]:
            variant=set(mp.m.links(mp.m.single(w,2 if mode==mp.t.LONG else 1)))
            delta=variant-all_old
            if mode==mp.t.LONG:
                assert not all_old-variant and len(delta)==2
                R=[{j-6:c for j,c in r.items() if j>=6}
                   for i,v,g,T in mp.t.effective(mode) if v==w for r in T]
                assert len(R)==8 and mp.t.sparse_rank(6,R,mp.t.P)==6
                assert all(j==w and len(x)==3 for i,j,g,a,b,x in delta)
            else:
                assert len(delta)==4
                assert all(j==w and not any(g) for i,j,g,a,b,x in delta)
            current-=all_old-variant
            current|=delta
        assert current==set(mp.m.links(mode))

chemistry()
L,C,X,D=soft()
H,count=hard()
tail(C,X,D,(4,)*6,659,41,5000)
hardprob()
witness()
U1,X1,D1=long_soft(C,2)
extra=[(1,1,2)]
U2,X2,D2=long_soft(extra,3)
assert set(X1)==set(X2) and D1==D2
tail(C+extra,X1,D1,(3,)*6+(4,),736,42,10000)
H1,f1=extension(True)
H2,f2=extension(False)
def core(z,loss):
    assert z==90 and len(loss)==count and not any(loss)
    print('hard checks',z,len(loss))
rank_checks([(L,H,288101,core),(U1,H1,10586,f1),(U2,H2,508226,f2)])
~~~
