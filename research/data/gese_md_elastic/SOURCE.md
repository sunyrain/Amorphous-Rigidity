# Ge–Se 坐标来源与复核

## 20% Ge 逆蒙特卡洛超胞

Georgios S. E. Antipas, [Data in Brief 4, 257–265 (2015)](https://doi.org/10.1016/j.dib.2015.05.024)，[全文及补充资料说明](https://pmc.ncbi.nlm.nih.gov/articles/PMC4510547/)，[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)。本目录的 antipas_ge_se4.csv 从原作者公开的 [mmc1.zip](https://pmc-oa-opendata.s3.amazonaws.com/PMC4510547.1/mmc1.zip) 内 SupercellData.rar 的 GeSe4.wpd 提取。使用未掺 In、3000 个原子的版本。没有执行报告所列的量化计算指令。

变更仅为提取原子编号、物种与每簇首个 XYZ 坐标，去除重复的邻域记录，按原文件顺序将 Å 化为整数微 Å。id 从 1 到 3000，前 600 为 Ge。保留相对于作者原点的正负号，尚未回卷。主盒长以微 Å 计为 (45042000, 45016000, 45028000)。对照使用周期像间距的逐轴众数 (45042210, 45016220, 45028420)。

文件的 SHA-256 如下。

~~~text
dbcda4a01b7a88a97dc6b6e1ebcb0fadc3b1d328759841ac2db213d20d7c0c36  mmc1.zip
083e73571c1f6c2954031d89a118b56414295f2ad090bb44fb3f6623e5d16abf  GeSe4.wpd
7336d23e258a77800a990310592d8f4c1bbfa05c39994384bfeded0a8f4fde08  antipas_ge_se4.csv
~~~

从项目根目录可核验补充档。需要能解 RAR 的 bsdtar，或自行解出同名文本。

~~~sh
curl -fL 'https://pmc-oa-opendata.s3.amazonaws.com/PMC4510547.1/mmc1.zip' -o /tmp/ge20-mmc1.zip
unzip -p /tmp/ge20-mmc1.zip SupercellData.rar > /tmp/ge20-supercell.rar
bsdtar -xOf /tmp/ge20-supercell.rar GeSe4.wpd > /tmp/ge20-GeSe4.wpd
python3 -B research/gese_md_elastic.py --wpd /tmp/ge20-GeSe4.wpd
~~~

## 另一个制备流程的 300 K 模拟轨迹

Francesco Tavanti 和 Arrigo Calzolari，[Materials Cloud 2023.35，版本 1](https://archive.materialscloud.org/records/zj0dz-yz218)，[原论文](https://doi.org/10.1021/acsomega.2c01359)，[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)。使用 [traj.zip](https://archive.materialscloud.org/records/zj0dz-yz218/files/traj.zip) 中三组非晶二元 Ge–Se PDB。只保留派生统计，不转存原轨迹。SHA-256 为 b9efa97775c9e845dc7f651a1c20f77173442d5e4b8183b56997a6c2a251ad5d。档案指定的模拟温度见 [README](https://archive.materialscloud.org/records/zj0dz-yz218/files/README.txt)。

可直接取得轨迹供复核。

~~~sh
curl -fL 'https://archive.materialscloud.org/records/zj0dz-yz218/files/traj.zip' -o /tmp/traj.zip
~~~

## 本次派生结果

- rmc.csv、md.csv 与 md_rounding.csv 是按原子约束计算的秩和负载方向数。m 为键数，rows 为实际全部行数，r 为固定盒秩，ra 为加入六列应变后的秩，q 为二者之差。xy_lower、off_lower、dev_lower 是模素数消元给出的方向秩下界，程序另验上界与之相等。wrong 按 Ge 四、Se 二度数计错配原子数。zero_modes 已减三个平移。
- last_a 和 last_b 是按距离排序后最末计入边的两个端点，编号从 1 开始。last_sq 和 next_sq 是最后计入和下一条边的距离平方。RMC 以微 Å 为单位，PDB 以毫 Å 为单位。RMC 中 cutoff 为 0 时按指定 m 截取，两距离平方之间任取不跨阈值的截断均可。md_rounding.csv 的 inner 和 outer 两类按距离区间上、下端排序，其两项平方值以半毫 Å 为单位。
- topology.csv 列出各类键数、连通分量数、最大分量大小及其独立周期绕行方向数 h。wrapping 为至少有一个非零周期绕行的分量数。
- steps.csv 分解三条临界接触的单键与角约束贡献。xy_trials.csv.gz 存本次计算的周期校正速度，单位为每单位工程剪应变的 $10^{-10}$ Å。原 XYZ 完全未作变动。重新求解时可得到不同的试速度，保存的向量可用整数运算独立复核。
- 角中心选择、物理限制与全部复核命令见[主文](../../GESE_MD_ELASTIC.md)。本次秩和试场由本项目计算，不能归为原数据作者的结论。
