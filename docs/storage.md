# 压力依赖的储库模型与波源分解

本版解决两个问题。血压下降时，血管储血能力的变化能否解释一部分停流压力偏差？在一个测点，哪些分量抬高或降低了收缩峰和舒张谷之间的压差？

沿用 [Alastruey 等的动脉树及末端作用研究](https://doi.org/10.1007/s10665-009-9275-1)、[平方根管壁与局部波速关系](https://pmc.ncbi.nlm.nih.gov/articles/PMC3111821/)以及 [Willemet 与 Alastruey 的联合波形分析，式 10–23](https://doi.org/10.1007/s10439-014-1087-4)。参见[作者论文目录](http://haemod.uk/publications)。线性 W2、历史压力和导管分量的定义见[原有实现](alastruey.md)。把总顺应性改为压力的函数、按体积积分、计算脉压与压力功贡献是本项目的扩展。

![两拍停流压力误差与第 27 段脉压分解](../validation/storage21.svg)

## 直接分析已附三出口扰动数据

在仓库根目录运行。每次使用一个新的结果目录。

```sh
a=examples/alastruey2009/history55
build/eon-wave "$a/tree.csv" "$a/full.csv" analysis --rho 1050 --bins 12 --nonlinear \
  --elastic-reservoir "$a/terminal.csv" 10000 0 --arrest "$a/arrest.csv" --matched "$a/matched.csv" 10000
```

这里的正常射血和停流数据来自 0.20 的[三处末端扰动](refine.md)。在同一入口驱动和粗网格下，匹配解仅取决于几何、材料、初态及参考阻抗，故与基线共用。这个精简示例保留入口及胸主动脉第 27 段中点。完整的基线粗、细网格各含 56 个测点。

- `--elastic-reservoir TERMINAL_CSV PD POUT` 使用完整管网的参考面积 A₀、参考波速 c₀、段长和末端参数求压力依赖顺应性。PD 为 A₀ 对应的共同参考压力，POUT 为末端流出压力，单位 Pa。使用前确认模型满足这一约定。它与 `--distributed`、`--history` 及周期平滑互斥。原有固定顺应性命令保持可用。
- `--arrest FILE` 提供独立的两拍入口停流参考，仅作比较。用于估计历史压力的末端停流流量仍由 `terminal.csv` 提供。因此该方法依赖末端数据，不能单凭一条入口压力波形完成。
- 原生停流表 `t,p_pa,q_m3_s[,max_volume_residual_m3]` 从零计时。[线性周期程序](periodic.md)的停流表由 `t,root_mid_p,root_mid_q` 和按 `tree.csv` 顺序排列的全部中点压力、流量组成，保留 `driven.csv` 的起始时刻。两者均要求完整两拍、入口零流量及与正常分支相同的初始入口压力。`history_check.csv` 从分支时刻起计时。
- `--matched FILE P_REF` 加载匹配末端复算。配合任一历史模型，程序自动输出波源记录。各测点的 P、Q、A 列、时钟和入口波形须与原文件一致对应。`--nonlinear` 同时输出[变波速方向分波](nonlinear.md)，需要同步面积。

| 文件 | 阅读方式 |
|---|---|
| storage.csv | 一拍射血和两拍停流的储库压力、瞬时总顺应性、固定顺应性对照及可选的原生停流压力。第 2 拍的射血列留空 |
| source_waves.csv | 总压力、总流量和六个可相加分量，逐时刻使用 Pa 与 m³/s |
| source_summary.csv | 各分量的均压、平均流量、脉压贡献、压力功及总压力峰谷时刻 |
| history_check.csv、history_intensity.csv | 比较停流参考、当前选用的 W2 和单指数。弹性模式中 w2 列使用压力依赖顺应性 |
| conduit.csv、history.csv、distributed.csv、windkessel3.csv | 配对导管和外周分离、历史分解以及 W2、W3 的储库和超额压力 |

## 储库计算

以同一时刻的共享压力 P 近似所有管段压力。令 kᵢ = ρc₀ᵢ²，则

$$
 A_i(P)=A_{0i}\left(1+\frac{P-P_d}{2k_i}\right)^2,\qquad
 C_T(P)=\sum_i\frac{L_i A_{0i}}{k_i}\left(1+\frac{P-P_d}{2k_i}\right)
 +\sum_j C_j\frac{R_{dj}}{R_{pj}+R_{dj}}.
$$

第一项来自各段体积对压力的导数。每段计一次，中点切分的两半各计自身长度。末端电容保持固定。程序拒绝任何血管越过平方根管壁的正根定义域。该关系适用于示例中的弹性壁，不能推广为所有生理条件下的压力与顺应性趋势。

取 RT = (平均入口压力 − POUT)/平均入口流量，αⱼ = Cⱼ Rpⱼ Rdⱼ/(Rpⱼ+Rdⱼ)。对每个时间区间按体积平衡更新压力。

$$
 \tfrac12 C_T' (\Delta P)^2+
 \left(C_T(P_n)+\frac{\Delta t}{2R_T}\right)\Delta P
 =\Delta t\left(\bar Q_{in}-\frac{P_n-P_{out}}{R_T}\right)
 +\sum_j\alpha_j\Delta q_j .
$$

储血体积增量按仿射顺应性精确积分，流量和排出项使用梯形积分，二次方程选取连续、正顺应性的根。正常与停流模拟都从入口首点压力出发，后者的入口流量为零，连续积分两拍。参考时间常数 RT·CT(PD) 只用于单指数对照。固定顺应性对照继续使用原有的分段线性流量解析解。

## 波源与贡献

在原生 1D 求解器中，用纯电阻 ρc₀/A₀ 替换全部 RCR 末端，电阻下游基准为 PD，从舒张参考构型和零流量启动，施加相同入口流量，仅计算第一拍。匹配压力减去 PD 得导管压力。正常压力减导管压力得外周压力。心源项取入口特征阻抗乘按到达时间平移后的入口流量，血管项取导管压力减心源项。默认延迟为路径上各段 L/c₀ 之和，可用 `--arrival ID 秒数` 覆盖。

| 分量 | 压力 | 流量 |
|---|---|---|
| outflow | 末端流出压力 POUT | 0 |
| older | H(t+T) − POUT | 按局部平均传导系数换算 |
| previous | H(t) − H(t+T) | 按同一系数换算 |
| peripheral | 外周压力减历史压力 H(t) | 外周流量减历史流量 |
| cardiac | 心源导管压力 | 心源压力除以局部特征阻抗 |
| vascular | 血管导管压力 | 导管流量减心源流量 |

入口给定流量，历史流量置零。远端按局部平均流量除以平均压力与 POUT 之差换算。既往心搏的细分假定心搏重复。导管与外周分离、心源与血管源分配仍借用了线性叠加。有限振幅波、沿程黏性和数值反射都可能进入剩余项。各分量还原总量只检验计算一致性。

各分量在同一对**总压力**峰谷时刻做差，故其和为局部脉压。负值表示这一项从谷值时刻到峰值时刻下降。压力功为每拍积分 ∫Pᵢ(t)Q(t)dt，所有分量使用同一实际局部流量。其和为局部 ∫PQ dt，数值依赖压力基准，不能据此定位能量的产生或耗散位置。

## 三组检验

非线性参考由 EONCardio1D 4381081 有限体积管网与内置 0D 三元件 Windkessel 逐步联立求解。基线粗网格 1871 个单元，时间步 50 μs。细网格 3703 个单元，时间步 25 μs。入口周期 1 s，采样 1 kHz，重构入口流量平均 93 mL/s。每组正常模拟取第 14 拍，并从该拍起始状态的副本连续停流两拍。正常和匹配分支使用相同几何、管壁、网格及入口驱动。

| 两拍历史压力均方根误差 | 单指数 | 固定顺应性 W2 | 压力依赖顺应性 | 相对固定 W2 降幅 |
|---|---:|---:|---:|---:|
| 基线粗网格 | 396.76 Pa | 284.43 Pa | 101.09 Pa | 64.46% |
| 基线细网格 | 396.82 Pa | 284.50 Pa | 101.16 Pa | 64.44% |
| 11、26、47 号扰动，粗网格 | 392.71 Pa | 281.46 Pa | 100.94 Pa | 64.14% |

细网格的 CT 从参考状态下 9.595 × 10⁻⁹ 降至第二拍末 8.374 × 10⁻⁹ m³/Pa。压力下降时，较小的顺应性使压力衰减更快，更接近这组管壁模型的停流解。残余偏差在第二拍末仍约 106 Pa。共享压力、忽略沿程损失和流动惯性等简化仍然存在。

- 解析无源衰减试验中，时间步减半后误差约缩小到四分之一。独立使用各段参考几何和末端流量做四阶 Runge–Kutta 积分，三组射血与停流压力的最大差分别小于 0.0025 Pa 和 0.00018 Pa。
- 两套基线网格共 112 条测点记录。逐样本独立求和，压力与流量的最大还原偏差分别低于 2 × 10⁻¹² Pa 和 4 × 10⁻²⁰ m³/s。脉压与压力功求和也分别核对了总压力峰谷之差和 ∫PQ dt。
- 细网格第 27 段中点，总压力在 0.043 s 取谷值，在 0.286 s 取峰值。心源、血管反射、本拍外周、上一拍和更早心搏对脉压的贡献依次为 +2.001、+4.534、+2.800、−0.827、−0.803 kPa，合计约 7.705 kPa。该结果取决于位置、延迟和模型假设。

[误差与守恒检查](../validation/storage-check.csv) · [两拍历史压力](../validation/storage-decay.csv) · [各测点分量](../validation/storage-sources.csv) · [第 27 段逐点波形](../validation/storage-m27.csv)

## 复现全部数据

需要 Python 3.10 或更高版本。默认从 [source55.zip](../examples/alastruey2009/source55.zip) 读取本轮原生计算的基线粗细网格与两次匹配复算。归档只含输入波形、拓扑、参数和运行记录。第一条命令重新计算储库和各波源，第二条绘图需要 Matplotlib 和中文字体。

```sh
python3 tools/validate_storage.py build/eon-wave check
python3 tools/plot_storage.py storage.png check
```

使用 `--driver path/to/eon-wave-55` 可重新生成两套基线网格及匹配复算。第三组始终使用 0.20 的扰动数据及本轮补充的匹配分支。也可用 `--raw DIR` 指定已包含 grid1、grid2、match1、match2 的目录。单独生成粗网格示例如下。

```sh
d=examples/alastruey2009
python3 "$d/inflow.py" > q.csv
build/eon-wave-55 "$d/arteries.csv" "$d/loads.csv" q.csv grid1 14 1 --history
build/eon-wave-55 "$d/arteries.csv" "$d/loads.csv" q.csv match1 1 1 --matched
build/eon-wave grid1/tree.csv grid1/full.csv baseline --rho 1050 --bins 12 --nonlinear \
  --elastic-reservoir grid1/terminal.csv 10000 0 --arrest grid1/arrest.csv --matched match1/full.csv 10000
```

原生程序的 `--matched` 只接受一拍。输入的末端表用于识别出口，纯电阻按原始几何重新计算，结果写入 matched_loads.csv。后处理程序的同名选项则读取匹配波形和参考压力。两者用途不同。
