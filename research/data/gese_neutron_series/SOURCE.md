# 天然同位素 Ge–Se 成分系列的出处与检验约定

Philip Salmon 与 Anita Zeidler，*Data sets for the paper “Topological Ordering and Viscosity in the Glass-Forming Ge-Se System: The Search for a Structural or Dynamical Signature of the Intermediate Phase”*，University of Bath，2018-01-08。[数据 DOI](https://doi.org/10.15125/BATH-00426) · [资料页](https://researchdata.bath.ac.uk/426/) · [学校研究门户](https://researchportal.bath.ac.uk/en/datasets/data-sets-for-the-paper-topological-ordering-and-viscosity-in-the/) · [Zeidler 等 2017 原文](https://www.frontiersin.org/journals/materials/articles/10.3389/fmats.2017.00032/full)

© University of Bath。资料页 JSON-LD 的三项 distribution 均标明 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)。保留以下原文件，不改字节。程序只读取其中的数表，计算得到的投影、界和模型解释均为本文工作，不代表原作者意见。

| 文件 | SHA-256 |
|---|---|
| [Figure2_Density_withCN.ogg](https://researchdata.bath.ac.uk/426/21/Figure2_Density_withCN.ogg) | fee1e343d5390c4000692898cdac50638ef55dc74ccd5154fae0623075ab2092 |
| [Figure6_StructureFactors.ogg](https://researchdata.bath.ac.uk/426/6/Figure6_StructureFactors.ogg) | 012adcbcd440ef6ae8c8347096481d0c241db70799c547d82e832dab22de00f9 |
| [Figure10_meanCN.ogg](https://researchdata.bath.ac.uk/426/10/Figure10_meanCN.ogg) | d7def18a492784e4f401739fb8788b713f2d366cd291b15a002f1854b09f1067 |

扩展名指 Origin 图文件。用 [gese_neutron_series.py](../../gese_neutron_series.py) 检查三个哈希后，在本版本的 Book 数表中按列名定位。实数记录起点为列名首字节加 65，前 5 字节为小端列长与换行。每条记录为两个零标记加一个小端 binary64。缺值码为 −1.23456789×10⁻³⁰⁰。未尝试实现通用 Origin 解析器。

## 资料对应

- 图 6 的 Book21_A 仅显式给出 595 个横坐标，从 0.30 到 30.00 Å$^{-1}$，间隔 0.05。纵坐标中多余的尾部不用。GEM 最初四项缺测，SANDALS 从 0.30 起。按论文 §3.2、图 6 曲线和高波数平台确认下表的加性错位。每列的下一列为其误差条。
- 图 10 的 Book1_A 给出组成，Book1_B、C 的非空位置核对两个仪器。不用图 10 的配位数作为独立测量。图 2 的 Book1_A、B、C 给出组成、室温质量密度和误差条。以各图中本组样品的顺序和论文组成对齐。图 2 比图 10 多 0.05087 一项。图 10 的 0.3802 无对应的图 6 结果。图 2 与 10 的 0.26905/0.26908、0.330/0.333、0.40006/0.400 标签不完全相同，三者均不用于核心区间结论。组成保留的位数不代表标定精度。论文给出的成分不确定度为 ±0.001。

| 仪器 | 图 6 的 Y 列 | 按上列顺序的 $x$ | 分别应扣 |
|---|---|---|---|
| GEM | B,D,F,H,J,L,N,P,R,T,V,X | 0,.100,.14998,.17486,.20016,.22993,.25056,.25966,.27907,.30209,.333,.4 | 0,.5,1,1.5,2.5,4,5,5.5,6.5,7,7.5,8 |
| SANDALS | Z1,AB1,AD1,AF1,AH1,AJ1,AL1 | .190622,.2099,.21843,.22993,.23549,.26908,0 | 2,3,3.5,4,4.5,6,0 |

## 预留范围与固定选择

在计算内窗投影前把以下约定写入本文件。已看过原文图、轴、配位数、若干波数点和整体高波数平台，属于同档案内的开发与预留，不是前瞻性盲试。

1. 预留 $0.19\le x\le0.24$ 的七条谱，含同一成分 0.22993 的两个仪器。开发主要用 GEM 的 0.17486、0.25056 和 SANDALS 的 0.26908，另看了其他窗外成分。
2. 主检验取 $(2.75,3.35)$ Å，中心 3.05，$\operatorname{sinc}^8(3.75t)$ 乘四次多项式。附加展宽检验取 $(2.57,3.175)$ Å，中心 2.90，$\operatorname{sinc}^2(6t)\operatorname{sinc}^6(3t)$ 乘四次多项式。后者系经过外窗选择的模型检验，针对原距离至多 2.375 或至少 3.35、相对位移各向同性且长度至多 0.24 Å。
3. 两步弦长的上界用 $\operatorname{sinc}^2(14t)\operatorname{sinc}^4(t/2)$，以 $1-(r/1.90)^2$ 乘 $\operatorname{sinc}^{10}(1.5r)$ 作低波数修正，体积系数 1.05。弦长均值在 1.90–5.50 Å 取遍，网格 0.005 加连续余量，2.50 Å 键长附加检验在均值 3.68 Å 分段。
4. 主情景对每项投影扣一份绝对加权误差条，另留每原子 0.010 用于采样、响应和系统偏差。数密度允许 ±0.00025 Å$^{-3}$，Ge、Se 散射长度各放一个原文括号宽度。另报两份误差条的灵敏度。没有给这些常数附加置信率。
