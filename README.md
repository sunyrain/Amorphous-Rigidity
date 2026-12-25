# 非晶网络的结构可辨识性与玻璃刚性转变

## 2026 年 12 月研究选编

**剪切论文 v0.2.0**　[八页预印本](publications/2026-12/six-shears/six-shears.pdf) · [十二组方向坐标](publications/2026-12/six-shears/shear-directions.csv) · [Zenodo](https://doi.org/10.5281/zenodo.25627916)

已校准方向时，六次读数最优。若每组方向在各自平面内有相同的未知角偏差，预设的线性公式至少要十一次，文中给出十二次等权方案。一般的十一次方案能否实现仍未解决。

[选编导读与复算](publications/2026-12/README.md) · [网络刚度的可辨识极限](publications/2026-12/network-bounds/README.md) · [六方向剪切定理（英文 PDF）](publications/2026-12/six-shears/six-shears.pdf) · [六尺寸软球数据与方法](publications/2026-12/soft-sphere-benchmark/README.md)

三项成果分别讨论参考弹簧网络、一般方向响应的精确求积与有限时间软球模拟。它们没有判定三维自由粒子在正温下是否会形成无相干衍射峰且具有永久刚度的平衡相。下方保留早期网络研究的阅读顺序。

**先读[离最初的目标还有多远](RESULTS.md)。** 给定一块玻璃的有效约束和参考结构，可以判定松弛以后还剩多少承载。只给平均配位 2.4，即使补上链长分布、零模密度和任意预先指定的有限阶原子结构统计，仍然可以在三维强网中得到相反的承载结果。真实样品的转变成分及 GPa 预测仍待解决。

[哪些结构信息决定刚性](RIGIDITY.md) · [按原三层目标验收](REVIEW.md) · [前沿、AI 研究与先例](research/FRONTIER_UPDATE.md)

本文是研究证明稿，尚未经同行评审或形式化验证。[复算与数据出处](#复算)列出环境、测试和第三方资料。若只想判断 2.4 能否预测真实玻璃的刚性，可先看[实验对照与缺口](RESULTS.md#glass-evidence)。

## 现在先读哪一篇　2026 年 12 月 20 日

| 物理问题 | 首选证明 | 重点 |
|---|---|---|
| 平均配位恰好 2.4，重排少量桥会怎样 | [静态承载 102](research/PURE_BRIDGE_NOISE.md) · [三维实例](research/PURE_BRIDGE_GEOMETRY.md) · [运动学 PK](research/PURE_BRIDGE_KINEMATICS.md) | 固定化学图，独立重排任意小的正比例就可能让无限强网全软。示例需近 180° 的 Se 键角 |
| 刚性团出现后，离真正承剪还有多少成分差 | [任意独立改链强度 98](research/CHEMICAL_ALL_ONSET.md) · [几何及物理提升](research/CHEMICAL_ALL_ONSET_PHYSICAL.md) | 三个给定三维基准上五个起点同一。严格高侧有唯一无限团且六向正定，严格低侧全软 |
| 临界点能否刚性团占比跳变、剪切却连续 | [稀少改链 92](research/CHEMICAL_BULK.md) · [临界传力 93](research/CHEMICAL_CRITICAL_LOAD.md) · [正侧定量下界 PL](research/CHEMICAL_PROBE_LOWER.md) | 小扰动、独立位置噪声等条件下临界强能为零，外钉却可锁住大多数单元。临界指数未定 |
| 两个不同的表观起点是否意味着一个中间相 | [有限样品 94](research/CHEMICAL_FINITE_BULK.md) · [直径 D1–D2](research/CHEMICAL_DIAMETER.md) | 两种中心检验的间距可以正比于边长倒数。在有限试样上相当于面积阶的改链次数 |
| 弱作用和观测时间能否区分低侧与临界点 | [扭转斜率 95](research/CHEMICAL_WEAK_ONSET.md) · [松弛面积 97](research/CHEMICAL_CRITICAL_RELAXATION.md) | 低侧、临界点都可无静态平台。局部扭转完全松弛时，多余应力积分一侧有限、另一侧发散 |
| 怎样用局部结构数据确定宏观模量 | [观察窗口 96](research/LOCAL_ELASTIC_LIMIT.md) | 极限律遍历，所有固定半径的带标记窗口逐一收敛，局部形变有一致控制，足以保证测得同一模量 |
| 抽查任意有限根桥都恰好独立，是否足以预测承剪 | [任意有限阶独立](research/CHEMICAL_KWISE.md) | 两条扫描匹配预定阶数内全部原子关联及零模、自应力密度曲线，20% Ge 时位于转变两侧 |
| 同一批 Ge 和 Se，为什么一硬一软 | [两桥交换 89](research/CHEMICAL_EXCHANGE.md) · [三维坐标与可分辨距离](research/CHEMICAL_EXCHANGE_GEOMETRY.md) | 给定 \(L\) 后起点精确可算。6.64 Å 内的全部有根三维环境相同 |
| 共边和长链怎样修正 2.4 | [整链消元 C1](research/CHEMICAL_CLOSURE.md) · [补偿定理 84 与整条路径 85](research/CHEMICAL_COMPENSATION.md) | 哪些结构条件足以只用两项化学统计判定转变两侧 |
| 化学图与每根键长都确定，还有遗漏吗 | [临界几何 82](research/CRITICAL_MECHANICS.md) · [逐键等长 83](research/ONE_SELENIUM.md) | 零模与自应力密度都消失，剪切仍可不同 |
| 知道更大邻域和更高阶结构，能否消除误判 | [同链长、同散射 C14–16](research/CHEMICAL_SEGREGATION.md) · [两条转变路径 C17–18](research/CHEMICAL_SWITCH.md) · [模量差下界 C19](research/CHEMICAL_GAP.md) | 预定任意有限观察能力，仍可保留不随之减小的差距 |
| 随机掺入加长和缩短的链后，2.4 还能精确到哪一位 | [独立混合 86](research/CHEMICAL_STABILITY.md) · [偏移与符号 87](research/CHEMICAL_DEFECT_EXPANSION.md) · [不同试样尺度 88](research/CHEMICAL_SCALES.md) · [每 90 层一层可变](research/CHEMICAL_STRIP.md) | 局部缺陷怎样改变贯通与弹性起点 |
| 密度、键角、每条链的扭转大小都相同，还缺什么 | [单链方位 99](research/ZIGZAG_SHEAR.md) · [无平移周期 100](research/DISORDERED_ZIGZAG.md) · [等密度的两臂 101](research/ZIGZAG_SIGNS.md) · [短 Ge 对检查](research/ZIGZAG_DENSITY.md) | 两条链在同一 Ge 上的配合能改变剪切和慢时间。一项五原子读数能分辨这对模型 |
| 公开三维反演能否直接用来判断 20% Ge 的承剪 | [3000 原子逐接触表](research/GESE_PARTITION.md) · [价态与秩](research/GESE_VALENCE_RANK.md) · [角度](research/GESE_VALENCE_ANGLES.md) | 将最近 3600 对全当键，平均度恰好 2.4。改为 Se 最多两键，任意选取都至多六颗完整 Ge 星同锁 |
| 放宽配位后，数清缺陷能不能判定承载 | [16 颗三配位 Se](research/GESE_VALENCE_TRICO.md) · [大窗口](research/GESE_VALENCE_TRICO_WINDOWS.md) · [二价下的长桥](research/GESE_VALENCE_POSITIVE.md) | 同一表、同一批缺陷，改变两根键在每胞的接法可翻转结论。实例需要长键及欠配位，另受角窗排除 |
| 真实玻璃支持哪一种解释 | [化学配方与预测](research/CHEMICAL_CALIBRATION.md) · [核磁与模拟交叉检验](research/CHEMICAL_REALITY.md) · [成键 Se 的成对检验](research/CHEMICAL_PAIR_BUDGET.md) · [测量量的选择](research/CHEMICAL_JOINT.md) | 对照同一口径的可测量量，列出无法共用的假设 |
| 20% Ge 附近的中子谱能限定哪些距离 | [17 个成分的中子检验](research/GESE_NEUTRON_SERIES.md) · [原表与误差约定](research/data/gese_neutron_series/SOURCE.md) | 先不判键就能约束近邻数。加入化学与距离条件后可限制二步弦长的标准差 |
| 可以用中子数据直接推翻哪些模型 | [短 Ge 对](research/CHEMICAL_DECORATED_NEUTRONS.md) · [键长展宽](research/CHEMICAL_SHELL.md) · [两桥交换的 3 Å 与 7.5 Å](research/CHEMICAL_EXCHANGE_SCATTERING.md) · [约 7 Å 的双窗检验 91](research/CHEMICAL_SHELL_GEOMETRY.md) | 固定三维模板后，重排所有允许层和链仍无法通过一项中程检验 |

### 结构统计与有限样品

* [低侧的指数衰减](research/CHEMICAL_SUBCRITICAL.md)与[有限判定尺度](research/CHEMICAL_SUBCRITICAL_SCALE.md)讨论外部夹持能传到多远。[精确成分下的秩涨落](research/CHEMICAL_SOFT_STATISTICS.md)和[邻域需要看多远](research/CHEMICAL_READING_LENGTH.md)给出另一种尺度。在给定的三态改链模型中，用带方向和边界标记的图案频数判断自由盒精确秩，典型所需半径为 $(\log N)^{1/3}$ 量级，$N$ 为盒边长。
* [两次参团跃变](research/CHEMICAL_DOUBLE_TRANSITION.md)可推广到[任意多次跃变](research/CHEMICAL_MULTIPLE_TRANSITIONS.md)。这是另构的周期图。[原子填充障碍](research/CHEMICAL_MULTINET_PACKING.md)排除了这些构造在给定键长与非键下限下的实现。普通金刚石改链的[桥角限制](research/CHEMICAL_DIAMOND_ANGLES.md)另行讨论。

### 复核关键推导

* **转变位置**见[事后选取边界的同时概率界](research/CHEMICAL_BULK_SURFACES.md)、[大盒分割、折点与临界涨落](research/CHEMICAL_BULK_REVIEW.md)、[临界线与化学噪声的响应](research/CHEMICAL_BULK_SLOPE.md)。[有限图消元](checks/chemical_bulk.py)和[斜率复算](checks/chemical_bulk_slope.py)用于检查局部恒等式。
* **临界弹性**见[单桥重抽与条件平均](research/CHEMICAL_BULK_REVIEW.md)第 13–18 节和[有限夹持样品的对数上界](research/CHEMICAL_CRITICAL_LOAD.md)。局部平衡应力的平均功是判别对象。
* **所有强度的连接与承载**见[有限窗与局部增强](research/CHEMICAL_PINNED_TRANSFER.md)、[独立增量与低密度](research/CHEMICAL_COVARIANCE.md)、[锁定团之间的距离](research/CHEMICAL_LONG_ARMS.md)、[传力证明](research/CHEMICAL_CONTACT_ONSET.md)、[每阶有限样品与参团率](research/CHEMICAL_RESIDUAL.md)及[没有无限团时的一项必要条件](research/CHEMICAL_NO_FREE_LOAD.md)。
* **有限阶独立与制备律**见[定理 K′](research/CHEMICAL_KWISE.md)第 9 节。在固定有限依赖距离、稀少改链等条件下，保证 2.4 已承载所需的独立阶数，三个给定基准分别为 26、256 和 54,446。

* **同图、异能量**见[临界应力核查](research/CRITICAL_REVIEW.md)、[共用 Ge 的扰动与有限观测](research/CRITICAL_SHARED.md)、[统一判键的基准网](research/DIAMOND_GEOMETRY.md)。
* **链长与坐标**见[共边多链模板](research/CHEMICAL_DECORATED_GEOMETRY.md)、[共角模板](research/CHEMICAL_ANGLE_GEOMETRY.md)、[混合长链](research/CHEMICAL_MIXED_GEOMETRY.md)、[环模板与失效读数](research/CHEMICAL_RING_GEOMETRY.md)及[两条扫描审查](research/CHEMICAL_SWITCH_REVIEW.md)。
* **稀疏改链的计数**见[金刚石最小缺陷 D1–4](research/DIAMOND_DEFECTS.md)、[653 线小集合](research/CHEMICAL_STABILITY_CUT.md)、[首次运动](research/CHEMICAL_STABILITY_MOTIFS.md)、[锁住 1018 个单元](research/CHEMICAL_POSITIVE_CUT.md)、[稳定性核查](research/CHEMICAL_STABILITY_REVIEW.md)、[有限消元](research/CHEMICAL_DEFECT_REVIEW.md)与[统一尺度核查](research/CHEMICAL_UNIFORM_AUDIT.md)。
* **有限试样**见[离散外割](research/CHEMICAL_CUT.md)、[首团](research/CHEMICAL_WINDOW.md)、[触发运动](research/CHEMICAL_TRIGGER.md)、[侧面](research/CHEMICAL_FACES.md)、[切角](research/CHEMICAL_CORNERS.md)、[共同波动](research/CHEMICAL_GAUSSIAN.md)及[复核](research/CHEMICAL_WINDOW_REVIEW.md)。
* **有限观测与标定**见[谱学含义](research/CHEMICAL_EVIDENCE.md)、[外部链表审查](research/CHEMICAL_EXTERNAL_CHECK.md)、[直方图](research/CHEMICAL_HISTOGRAM.md)、[无标号配对](research/CHEMICAL_HISTOGRAM_PAIRS.md)、[识别尺度](research/CHEMICAL_HISTOGRAM_RATES.md)和[自标定](research/CHEMICAL_HISTOGRAM_ADAPTIVE.md)。

## 其他成分路径、弱作用与测量时间

| 物理问题 | 最短阅读路径 |
|---|---|
| 同为 20% Ge，能否准确算出起点和等号处 | [三种相及一项 Ge 三角形判据](research/ROUTING_CLOCK.md) · [无限刚体树与回路比例](research/ROUTING_ONSET.md) · [弹性上界](research/ROUTING_MODULUS.md) · [有向通路与电导](research/ROUTING_FLOW.md) · [弹性下界](research/ROUTING_BRANCH.md) · [谱矩及独立复核](research/ROUTING_REVIEW.md) |
| 整条成分扫描和秩都正确，重建还会判反吗 | [定理 80 与四点读数](research/ENTROPY_RECONSTRUCTION.md) · [定理 81 的整条扫描](research/ENTROPY_LIMIT.md) · [有限阶独立](research/MOMENT_LIFT.md) · [逐成分秩配平](research/CURVE_MATCH.md) · [联合熵配平与复核](research/ENTROPY_REVIEW.md) |
| 哪些真实来源坐标无法据以预测承载 | [3,000 原子反演、19 帧模拟与可承载闭路的检验](research/GESE_FORCE_PATHS.md) |
| 同一份结构资料能否容许相反的宏观刚性 | [定理 68](HIDDEN_TRANSITION.md)将三维承载起点化为贯通概率。[自由秩的独立调节](research/INDEPENDENT_RANK.md)在同一套几何中处理原第三个结构问题。另见[夹持能量](research/CHANNEL_ENERGY.md)与[秩配平](research/RANK_COMPENSATION.md) |
| 百分点级的成分变化何时有效 | [380 原子上替换相同三颗的两种后果](PERIODIC_GERMANIUM.md) · [三维成分扫描与长链对照](research/COMPOSITION_PATH.md) · [独立重排的几何](research/GENERIC_RESPONSE.md) |
| 加入一颗 Ge 怎样改变承载起点 | [独立替换与承载公式](research/COMPOSITION_ONSET.md) · [直接连接和经中间刚体连接](research/COMPOSITION_SERIES.md) · [原 380 坐标的逐位替换](research/COMPOSITION_ORIGINAL.md) · [定理 77 的选位与临界成分](research/SUBSTITUTION_LAW.md) |
| 何时二点数据够用，何时需要三点 | [定理 78 的径向计数](research/RADIAL_INFERENCE.md) · [定理 79 的三角形计数和秩配平](research/PAIR_SELECTION.md) · [79A–C 的任意阶读数和弱扭转](research/SELECTION_REVIEW.md) · [同胞内的协同取代与反复转变](research/PAIR_ROUTING.md) |
| 全面承载与出现无限刚性团是否同一件事 | [固定成分的单一起点与单轴例外](research/GENERIC_ONSET.md) · [定理 76 的力集中界](research/FLOW_TAIL.md) · [阈值证明复核](research/ONSET_REVIEW.md) · [稀疏删除的已证部分](research/THINNING_RESET.md) |
| 实验哪些信号能分辨模型 | [20% 前后超声](research/GESE_EVIDENCE.md) · [桥比例区间](research/GESE_SELECTION.md) · [三套几何](REFINED_GEOMETRY.md) · [定理 67 的二十个匹配量](MATCHED_OBSERVABLES.md) · [可以排除这些样本的预留波段](research/GESE_RANGE_TEST.md) · [结构和模量交叉检验](research/GESE_COUPLED.md) |
| 拿到真实反演坐标后还缺什么 | [公开坐标和 MD](research/GESE_MD_ELASTIC.md) · [定理 69 的配位障碍](research/VALENCE_DISTANCE.md) · [定理 70 的 64 张候选图](research/EXCHANGE_CUBE.md) · [同位置换键后的能量](research/EXCHANGE_ENERGY.md) · [定理 71 的严格等长重建和最小位移](research/IDEAL_EXCHANGE.md) · [四个存档样点的能量](research/IDEAL_ENERGY.md) |
| 加上弱扭转后还分得清软硬吗 | [定理 65 的二面角能量](TORSION_CROSSINGS.md) · [定理 66 的全区间排序](SHEAR_ENVELOPE.md) · [定理 72 的模量尺度律](WEAK_CHANNELS.md)及[核查](research/CHANNEL_REVIEW.md) · [八条候选扭转中的六条](research/WEAK_PREDICTION.md) · [弱中心力的精确半径](research/WEAK_EXACT.md) |
| 知道多少结构才能把模量误差压下来 | [定理 61 的充分条件](STRUCTURAL_PREDICTION.md) · [定理 73 的匹配界](PREDICTION_LIMIT.md) |
| 快速加载时的刚度能否说明长期仍能承力 | [定理 74 的损耗频带](RELAXATION_BAND.md) · [定理 75 的静态平台精确区间](STATIC_INFERENCE.md) · [过冷液体和室温玻璃的实际频谱证据](research/GESE_SPECTRA.md) |
| 怎样把单胞结论推广到真正无周期的样品 | [层状推导](LAYER_CERTIFICATE.md) · [逐层扰动](research/MATCHED_RADIUS.md) · [三维独立位置扰动](research/MATCHED_TORUS.md) · [有限原子补片](research/MATCHED_PATCH.md) · [三维替换](research/THREED_MIX.md) |
| 只给成分和链分布，能否从统计规律推算 | [候选结构概率律](ENSEMBLE.md) · [空间统计](SPATIAL_LAW.md) · [20% 的选择判据](research/GESE_SELECTION.md) |

下列旧文按推导依赖保留。各文有自己的假设，不能把所有加强条件合并到一对试样上。

## 按问题读证明

| 想核查的物理问题 | 证明和结果 |
|---|---|
| 一条 Se 链限制了两端的哪些运动，计数何时失效 | [I　从硒链到刚性矩阵的秩](CHAIN_RIGIDITY.md)。分割公式给出长链内部和跨组协同两类零模 |
| 20% Ge 究竟在刚性转变的哪一侧 | [II　同结构数据下的两条成分曲线](GLASS_TRANSITION.md)。第 1 节列结论，第 8 至 11 节证明模量和弱作用，第 12 至 13 节给出同秩及全网刚性反例 |
| 哪些零模可以由局部结构直接计数 | [III　六个连续 Se 和共边约束](CHAIN_OBSERVABLES.md)。固定 Ge 星后有一组只移动四个原子的基，第 7 节还把完整几何链长分布放进转变构造 |
| 拿到原子坐标，怎样判断它是否真的能传递剪切 | [IV　保留原始权重的位移与受力判据](CHAIN_ENERGY.md)。含链内消元、低频附加惯性、可传力的必要条件和跨尺度小割上界 |
| 结构假设能否同时符合中子和核磁赋值 | [V　公开 GeSe₃、GeSe₄ 数据复算](research/BATH_DATA.md)。区分处理后曲线的配对计数、已测波数的误差预算和有待核实的结构假设。另有[GeSe₄ 和 GeSe₃ 公开原子模型的链计数检验](research/CHAIN_AUDIT.md) |
| 要求统计各向同性、统一窄键长带和局部近正四面体会怎样 | [VI　几何限制下的两条转变曲线](TETRAHEDRAL.md)。两侧阈值仍严格分离，但构造允许许多非键距离短于键长 |
| 局域冗余没有贯通时，强网的模量能否任意变化 | [VII　由体积和剪切反推承载路径](BRIDGE_ELASTICITY.md)。推导 Cauchy 关系和横向游走判据，附[共振模量复算](research/ELASTIC_DATA.md) |
| 零模、自应力密度及短链分布全相同，还能区分中间相吗 | [VIII　相同约束收支的两条扫描](INTERMEDIATE_PHASE.md)。第 1 节给阈值，第 7 节算解析模量，第 8 节逐段对比刚性、冗余、剪切 |
| 在普通低频声学谱下，真能只靠孤立的局域冗余团承载吗 | [IX　从原子受力矩阵到低频谱](ACOUSTIC_SUPPORT.md)。共同运动条件下，删去所有未进入无限自应力支撑的约束仍保留整个弹性张量 |
| 自应力很多，为什么可能没有残余内力 | [X　局部失配的响应](MISMATCH.md)。区分随机角、键长和全体共同膨胀的偏好，证明两种极限次序的二阶系数 |
| 能否用低频振动态密度检验应力贯通 | [XI　声学计数下界及参与质量](DEBYE_BOUND.md)。从三种平移的谱系数出发，消去对额外滑移的预设，推导弱作用窗口与长链质量修正 |
| 只让玻璃内部一块区域的键偏好膨胀，松弛后能量还剩多少 | [XII　内部膨胀与剪切](INCLUSION.md)。从原子矩阵给出局部加载的多场极限，推导何时恢复连续弹性的球内膨胀能 |
| 测局部膨胀能否反推出承载路径 | [XIII　由局部加载反推全部静态张量](LOCAL_TEST.md)。一个球形加载的定量下界、各向异性的加载设计，六个加载检查共同运动 |
| 配平完整静态模量后，非均匀响应还可能不同吗 | [XIV　相同张量下的局部加载反例](DIRECTIONAL.md)。沿 22 个方向构造，严格配平 21 个均匀弹性系数，另给出六场精确数值对照 |
| 弱相互作用会在什么长度上消除这种差异 | [XV　相对滑移、弱刚度与尺度](WEAK_LOCKING.md)。给出双重极限和能量的连续过渡公式，并讨论强网零模被抬升时的额外条件 |
| 长链变多为什么不一定有更快的高频声速 | [XVI　平面波、声速与谱权重](PLANE_WAVES.md)。长波投影定理，附 [2026 年 Ge–Se 散射结果的条件检验](research/IXS_CHAINS.md) |
| 每个柔性模对长波能扣掉多少质量 | [XVII　同一条链上的完全相消与非零激发](SILENT_CHAIN.md)。等长、等角、固定端点的有限变形，每个模式平均至多扣去 4/3 个 Se 质量，且可取到 |
| 只看纵波能否识别承载部分的相对运动 | [XVIII　方向声谱与贯通弹性](POLARIZATION.md)。用纵、横投影谱的集中程度，给全部非均匀能量和贯通模量的误差界 |
| 正频累计数受三次方控制时，结构阶数对秩和剪切各有多大用 | [XIX　秩误差的最优三次方律](RANK_LAW.md)。得到统一的秩误差上界、达到该阶的短链网和全部共同刚性时仍存在的固定模量差 |
| 低频振动数何时恰好由声速给出 | [XX　从平稳原子矩阵到精确低频系数](DEBYE_EXACT.md)。含严格零模的质量扣除，以及模量和低频系数同时相等、局部松弛仍不同的配对 |
| 四、五元环共用原子时，抵抗局部膨胀还需多少独立约束 | [XXI　扣除局部环后的能量界](RING_BUDGET.md)。把余下的自应力维数和响应半径联系起来，另附[两份公开模型的短环柱高复核](research/RING_AUDIT.md) |
| 一个区域想膨胀，远处能测到怎样的反力 | [XXII　远场、失配涨落与自应力空间分布](FAR_STRESS.md)。两球交叉能、随机应力中心极限和投影远距离下界 |
| 怎样分开有限样品的平衡误差和周期像影响 | [XXIII　球面虚功恒等式与周期盒](FINITE_PRESSURE.md)。单份构型的严格平衡检查、周期解析式和[84 组离散弹簧网对照](research/data/two_balls.csv) |
| 五颗 Se 就能产生很低的频率吗 | [XXIV　三重螺旋的奇异构型](HELIX_FOLD.md)。六键方向重复、端部刚度、四次恢复势、双稳态和临界拉伸量 |
| 软链增加时，玻璃一定丢失剪切刚性吗 | [XXV　从固定端谱到全网正频计数](HELIX_SPECTRUM.md)。零模扣除、稳定背景下的精确三支判据和静态不变的多种低频幂次 |
| 微弱扭转何时显著增加端部刚度，拉压为何不对称 | [XXVI　弱扭转与有限形变](HELIX_RESPONSE.md)。固定端频率、三种平均响应和拉伸压缩的联合过渡函数 |
| 周围网络能退让时，弱扭转还会增加多少模量 | [XXVII　全网平衡后的首项](HELIX_NETWORK.md)。给出背景顺应性的精确修正及强网已经有正剪切时的平方根实例 |
| 两批振动都呈三次方时怎样分开，弱力打开后怎样复核 | [XXVIII　低频累计系数和扭转尺度](HELIX_TAIL.md)。同一顺应性给出软模增量以及进入普通声学区的判据 |
| 配位有缺陷时，固定全部 Ge 和第一圈原子还剩多少运动 | [XXIX　固定星集合与短支撑零模](PINNED_DEFECTS.md)。任意配位的分割公式、六成判据及[七个核磁点与四份 GeSe₉ 模型的复算](research/GESE9.md) |
| 能否只让最近邻成键，同时避免把不同原子挤在一起 | [XXX　四面体小笼、接头和条带](RIBBON.md)。整数坐标、最短非键距、封边、刚性和可动两种接法 |
| 排除所有短非键接触，能否使转变仍分居 20% 两侧 | [XXXI　单一上截断的三维转变定理](DISTANCE_TRANSITION.md)。统一避让、两种成分标定及用核磁排除这一具体构造 |
| 要求两边总秩也相同，并压低配位冗余和长链数，能否匹配一个核磁点 | [XXXII　近等约束的短链转变定理](NEAR_MAXWELL.md)。条带只用至多九颗 Se、配平全网分量数，20% Ge 时取 Se–Se–Se 中心比例 34.7% |
| 逼近等约束时能否保持固定正密度 | [XXXIII　平行条带和固定数密度](BUNDLES.md)。先选小正密度，再令零模和额外自应力密度的余量变小，仍有大孔隙 |
| 两块都必须是固体时，严格几何和等秩能否限制剪切差 | [XXXIV　同一份数据的秩和剪切区间](SHEAR_RANGE.md)。20% Ge 保留一个核磁比例，右侧可取零模密度为零。剪切范围从零到共同正数，覆盖原三层 |
| 加入共边和二 Se 链，还能分开转变与剪切吗 | [XXXV　共边零模下界附近的承载](EDGE_SHARING.md)。在 20% Ge、共边 Se 8%、两邻居均是 Se 34.7% 的条件下，使两侧零模密度逼近 0.064，完整链计数相同。不能同时拟合指定的中子分函数 |
| 2.4 能否预测承剪起点，微小成分变化如何影响整网 | [XXXVI　零模下确界和可分开的两个起点](COORDINATION.md)。从共边比例得到允许零模密度为零的最早成分下确界，构造局部变化很小的同数据材料族 |
| 小比例原子重接的影响能被微弱扭转抹平吗 | [XXXVII　局部重接、扭转刚度与剪切误差](WEAK_TORSION.md)。改动区的能量占比控制刚度变化。固定扭转代价时，前述交换构造的模量差随关联阶数指数缩小 |
| 有哪些局部条件能保证有限阶数据足以预测剪切 | [XXXVIII　局部刚性下界与有限阶弹性预测](STRUCTURAL_PREDICTION.md)。无需共用点集，给出相对误差和加弱弹簧后的小参数上下界 |
| 为什么一条链增加了硬约束，样品的弹性仍能完全不变 | [XXXIX　六连续 Se 中央扭转的消元](CHAIN_TORSION.md)。新增内部扭转独立消除链内零模，端部能量保持原值，条件可从坐标检查 |

**适用范围。** 理论研究零温、小应变、全键角、无预应力的强键网络，弱作用为单列的对照。刚性分量、零模密度、力平衡和松弛模量分别判定。20% 是平均约束收支的参照成分。构造的临界点和弱作用尺度没有拟合任何玻璃。真实材料的玻璃化温度、中间相边界、残余应力和临界指数仍未确定。文稿和代码均为项目内部的研究与自检，未经独立同行评审或形式化验证。

## 更早的三层数学问题

[研究定义](DEFINITIONS.md)固定材料参数、观测和真实夹持边界。[第一组构造](PROOFS.md)证明秩密度可以不同，两边满秩时正剪切模量之比可以任意大，另可在统一稳定下界下保持固定绝对差。[各向同性构造](ISOTROPIC.md)进一步给出体积模量、剪切模量和秩密度的联合范围。[共用光滑对势](COMMON_POTENTIAL.md)处理相同人工势下的基态。这几份稿件有各自的材料假设，不能把它们的加强条件直接叠加到新转变模型上。

## 复算

在仓库根目录用 Python 3.12 创建本地环境，安装[核验依赖](requirements-research.txt)。准备好 C++17 编译器。下列命令适用于 macOS 或 Linux 的常用 shell。

~~~sh
python3.12 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements-research.txt
python -B checks/pure_bridge_noise.py -v
python -B checks/pure_bridge_kinematics.py -v
python -B checks/gese_neutron_series.py -v
~~~

完整检查、扩展参数及其他数据审计可按下列顺序运行。默认发现命令会跳过三项耗时检查，第二条命令显式启用它们。

~~~sh
.venv/bin/python -B -m unittest discover -s checks -p '*.py' -v
.venv/bin/python -B checks/weak_gese_prediction.py -v --exact --torus --six
.venv/bin/python -B research/gese_valence_angles_test.py -v
.venv/bin/python -B research/gese_valence_trico_test.py -v
python3 -B research/chemical_shell_obstruction.py
python3 -B checks/chemical_exchange_geometry.py -v
python3 -B checks/chemical_pinned.py -v
python3 -B research/bath_diagnostics.py
python3 -B research/elastic_diagnostics.py
python3 -B research/chain_audit.py
python3 -B research/ring_audit.py
python3 -B research/ixs_chains.py
python3 -B research/silent_chain.py
python3 -B research/periodic_balls.py
python3 -B research/gese9.py
~~~

本次公开版本分批核验了 `checks/` 中的 1,087 个不同测试。先运行默认套件并另跑扩展项，再从待提交副本复跑新增和修改的 52 项。有限核验覆盖代数证书、离散构造和数据处理，宏观极限仍依赖各篇证明。

### 数据出处与使用范围

* Georgios S. E. Antipas 的 [GeSe₄ 反演及提取步骤](research/data/gese_md_elastic/SOURCE.md)，Francesco Tavanti 和 Arrigo Calzolari 的 [Materials Cloud 轨迹与档案说明](research/data/gese_partition/SOURCE.md)，Philip Salmon 和 Anita Zeidler 的 [Bath 天然同位素中子系列](research/data/gese_neutron_series/SOURCE.md)各按来源标明的 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) 保留署名及改动说明。另见 [Bath 数据读取](research/BATH_DATA.md)和[部分结构因子检验](research/GESE_RANGE_TEST.md)。
* [力场计算](research/GESE_FORCE_PATHS.md)和[共振数据](research/GESE_SPECTRA.md)另列来源。第三方许可仅适用于各自标明的资料。早期排版脚本位于 `source/`，核验研究结果无需生成 PDF。

### 其他专项核验

单项数据审计脚本可用标准库。全库测试之外建议按[定理 71 第 5 节](research/IDEAL_EXCHANGE.md)重算 148 个原图证书和 132 个等长几何的代数下界。另有[观测区间交叉核验](checks/medium_crosscheck.py)、[联合秩](checks/independent_rank.py)、[完整通道](checks/hidden_channels.py)与[成分路径](checks/composition_path.py)。可选的[离散网重算](research/two_balls.py)需要 NumPy，[原始环图核对](research/ring_audit.py)和[核磁点读取](research/gese9.py)的可选源文件校验需要 PyMuPDF。新测试分别覆盖[刚性秩和转变构造](checks/selenium.py)、[局部模式与链长配额](checks/chain_observables.py)、[能量消元与力矩平衡](checks/chain_energy.py)、[中子数据](checks/neutron.py)、[近四面体几何和计数](checks/tetrahedral.py)、[桥、环和力矩](checks/bridges.py)、[中间区扫描](checks/intermediate.py)、[低频谱](checks/acoustic.py)、[失配能量](checks/mismatch.py)、[声学计数与质量修正](checks/debye.py)、[原子模型的配额与窗口](checks/chain_audit.py)、[局部膨胀及反问题](checks/inclusion.py)、[全张量配平与薄层加载](checks/directional.py)、[弱作用过渡](checks/locking.py)、[长波与成分配额](checks/plane_waves.py)、[六硒链的精确反例](checks/silent_chain.py)、[声谱极化与方向张量](checks/polarization.py)、[谱矩、零模与稀疏承载路径](checks/rank_law.py)、[局部投影、多场质量和谱计数](checks/debye_exact.py)、[短环、局部膨胀和环数](checks/ring_budget.py)、[远场系数、协方差与格点对照](checks/far_stress.py)、[角虚功、球面与周期和](checks/finite_pressure.py)、[三重螺旋的左右核与二次不相容](checks/helix.py)、[五 Se 链的消元、核扣除和谱比较](checks/helix_spectrum.py)、[扭转导数和有限形变积分](checks/helix_response.py)、[链端反力与全网反馈](checks/helix_network.py)、[带符号惯性与软模系数](checks/helix_tail.py)、[有缺陷的分子图和核磁数据](checks/pinned_defects.py)、[四面体条带的整数间距与配位](checks/ribbon.py)、[单截断结构的成分与核磁预算](checks/distance_transition.py)、[两列短条带](checks/ladder.py)、[分量补偿和约束收支](checks/balance.py)、[多层核心与固定密度](checks/bundles.py)、[传力球冠、纵向投影和分层树](checks/shear_range.py)、[共边和二 Se 链](checks/edge_sharing.py)、[混合链的严格区间证书](checks/mixed_es.py)、[共边修正与成分路径](checks/rigidity_answer.py)、[夹持反力和新增约束](checks/load_update.py)、[弱扭转和相对刚度界](checks/weak_torsion.py)、[预测区间、空格变量和离散插值](checks/structural_prediction.py)、[硒链扭转与端部刚度](checks/chain_torsion.py)。先前的[核验记录](research/VERIFICATION.md)、[各向同性参考](research/isotropic-references.md)、[对势参考](research/potential-references.md)按相应版本保留。有限计算只核对局部秩、代数恒等式、计数和公开数据，不能替代平稳极限与宏观下界的证明。
