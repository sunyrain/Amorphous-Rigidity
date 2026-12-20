# Ge–Se 分割秩检验用的档案和数据字典

核对日期为 2026 年 12 月 20 日。以下坐标文件均不含逐键强弱或完整化学键表。除原作者的档案外，这里的秩、分摊与分类都由本项目计算。

## 1　GeSe₄ 反演

Georgios S. E. Antipas，[Data in Brief 4, 257–265 (2015)](https://doi.org/10.1016/j.dib.2015.05.024)，[全文及附档](https://pmc.ncbi.nlm.nih.gov/articles/PMC4510547/)，[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)。[原始下载](https://pmc-oa-opendata.s3.amazonaws.com/PMC4510547.1/mmc1.zip) 内 SupercellData.rar 的 GeSe4.wpd 是纯文本报告。[本地副本](GeSe4.wpd.gz) 只加 gzip 无损压缩，未改动正文。不执行文内的任何计算指令。

以原作者的编号读取每个邻域首个位置，得到 600 个 Ge、2400 个 Se。沿用[已有中心表](../gese_md_elastic/antipas_ge_se4.csv)及[从附档校对 45812 条邻域记录的步骤](../gese_md_elastic/SOURCE.md)。报告的正交周期盒长为 45.042、45.016、45.028 Å。用周期像间距逐轴众数 45.042210、45.016220、45.028420 Å 单独复核。报告所列半径 4.740 Å 是邻域截取距离，没有指定这些邻居都成键。

~~~text
083e73571c1f6c2954031d89a118b56414295f2ad090bb44fb3f6623e5d16abf  GeSe4.wpd
4638ee23b4f5727ef862887712b00cf2bd31e51339d1145a37bb378fb075b7ba  GeSe4.wpd.gz
7336d23e258a77800a990310592d8f4c1bbfa05c39994384bfeded0a8f4fde08  antipas_ge_se4.csv
~~~

## 2　300 K 模拟轨迹

Francesco Tavanti 和 Arrigo Calzolari，[Materials Cloud 2023.35 v1](https://archive.materialscloud.org/records/zj0dz-yz218)，[来源元数据与授权](https://archive.materialscloud.org/api/records/zj0dz-yz218)，[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)，[论文](https://doi.org/10.1021/acsomega.2c01359)。[本地 traj.zip](traj.zip) 与[原档](https://archive.materialscloud.org/records/zj0dz-yz218/files/traj.zip) 逐字节相同。仅读取三份非晶二元 PDB 的 CRYST1 周期盒和 ATOM 位置，无 CONECT 表。[档内说明](https://archive.materialscloud.org/records/zj0dz-yz218/files/README.txt)及每帧的物种计数用于确认模拟条件。各组多帧来自同一轨迹。

~~~text
b9efa97775c9e845dc7f651a1c20f77173442d5e4b8183b56997a6c2a251ad5d  traj.zip
~~~

## 3　另一份输入坐标

Han Liu 和 Mathieu Bauchy 的 [GeSeForcefield](https://github.com/SOFT-AI-Lab/GeSeForcefield) 固定到[版本 211c0b5](https://github.com/SOFT-AI-Lab/GeSeForcefield/tree/211c0b57e5486fb2eb8a9eb2e35424052aaa3dd7)。[输入表 GeSe2.dat](https://raw.githubusercontent.com/SOFT-AI-Lab/GeSeForcefield/211c0b57e5486fb2eb8a9eb2e35424052aaa3dd7/MDsimulation/GeSe2.dat) 与 [in.GS2.lammps](https://github.com/SOFT-AI-Lab/GeSeForcefield/blob/211c0b57e5486fb2eb8a9eb2e35424052aaa3dd7/MDsimulation/in.GS2.lammps) 给出三向周期边界。脚本先读此表，之后才最小化、升到 2000 K、冷至 300 K 并写 GS2b.dat。[版本内文件清单](https://api.github.com/repos/SOFT-AI-Lab/GeSeForcefield/git/trees/211c0b57e5486fb2eb8a9eb2e35424052aaa3dd7?recursive=1) 未见该输出表或生产轨迹。没有查到对输入表的明确再分发许可，此处仅存检验数值及读取脚本。

输入为 1080 Ge、2160 Se，类型依质量 72.63、78.971 识别。立方盒从 −15.35 到 30.7 Å。全部十进制乘 100000 后化为整数，不取整截尾。逐原子按类型及模 15.35 Å 的三坐标分组，每组的像指标恰为三维各取 −1、0、1 的全部 27 个组合。故只在 40 Ge、80 Se 的重复单元计算，统计编号按文件中首次出现的次序。输入表标题含 ab initio 字样，无法单凭此标题认定其制备历史或温度。

~~~text
f832b8e47bc8ea4fe14489b7118ef532f84bc99218aa9e6af946584c8d01beee  GeSe2.dat
578a2940bd61d6e40852465857238e39859d772f4c761286a988e5d8d77092c5  in.GS2.lammps
~~~

## 4　复算表

- [rmc.csv](rmc.csv)、[md.csv](md.csv)、[input.csv](input.csv) 用相同程序计算。unit 是每 Å 的整数单位。rule 为距离截断的整数值或 ordered 指定的前 m 对。last_sq、next_sq 为最后纳入和下一接触的距离平方，last_a、last_b 为从 1 开始的末对编号。wrong、isolated、leaves 分别按全候选图统计非理想度数、零度及一度。blocks、largest 是平衡块数及其最大星数，cross 是跨块或平移不符的铰数。rho、r 分别是每周期的刚体速度秩和原子速度秩，null 为 3n−r。stars 数整星刚体速度被外钉固定的中心，atoms 数原子速度被外钉固定的位置，star_Ge、atom_Ge 给其中 Ge 数，star_wrong 是被钉整星中失配的中心数。
- [crossing.json](crossing.json) 按两套盒长独立列出第 3509 对的压缩铰秩、应力支撑边的原子编号、支撑闭路增益、余部的块数与星数、被钉星和原子编号。编号从 1 开始。
- [split_rmc.csv](split_rmc.csv) 与 [split_md.csv](split_md.csv) 按截断和 Ge 上限分别计数，Ge_cap 为 0 时不限制。stars 为局部路径组合数，bundles 为同端路径子列数，denominator 是分摊公分母，support 是反向最优性证书的非零行数。charge 为最优最大负担，gap 为距 6 的余量。只有 gap 为正才填自由整星 Ge 上限。后三类局部筛选读数及补充分摊只用于主分摊未能给出正余量的 MD 帧。
- [split_rmc.json](split_rmc.json)、[split_md.json](split_md.json) 存按顶点路径和周期增益排序的路径表摘要、各分摊的公分母和小编号端的分子、局部星非负整数权重。另一端分子用总容量乘公分母后减去已存分子得到。额外筛选证书在同一键名末尾加 -filtered。更换线性规划器可得到不同的最优证书，整数验证只要求上、下界相合。

[分割秩主文](../../GESE_PARTITION.md)与[价态检验](../../GESE_VALENCE_BULK.md)说明这些数何时能用于力学。
