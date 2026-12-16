# 从测点追踪多次反射

[Alastruey 等（2009），第 5 节](https://doi.org/10.1007/s10665-009-9275-1) 给出了逐路径传播和散射的计算方法。[Davies、Alastruey 等（2012）](https://pubmed.ncbi.nlm.nih.gov/22802223/) 研究了远端反射的衰减及再反射可能造成的波陷获。两篇研究均收录在[作者论文目录](http://haemod.uk/publications)。本版沿用前者的血管参数，把后者提出的问题转化成两个可复算的模型实验。

- 从指定测点发出单位压力波，沿直达路径到达下游各节点。如果在某处发生单位反射，多少压力能沿原路返回？
- 只改变一个末端电阻时，首个回波能解释多少入口后向压力变化？后续反射的计算结果与独立的 1D 有限体积解相差多少？

![根部回波增益及 0D 末端干预的 1D 验证](../validation/returns55.svg)

图 A 的蓝线连接沿 1→2→14→18→27→28→35→37→39→41→43→44→46→49 的节点，灰点是其他位置。纵轴为对数刻度。图 B 画出 80–200 ms，误差使用从 0 开始的全部 800 个样本。所有数据来自模型。没有使用 2012 年受试者的压力或速度数据，未估计人体反射距离或指数衰减常数。

## 使用

沿用[图文件、入口和测点约定](tracking.md)。以下命令适用于单配置构建。Windows 多配置构建的程序通常位于 `build/Release` 下。每次选择新的输出目录。

```sh
build/eon-track examples/alastruey2009/tree.csv 1 1 .5 2 results/tree --rho 1050 --floor 0 --reflections
build/eon-track examples/alastruey2009/arteries.csv 1 1 0 .2 results/root --rho 1050 --reflections
build/eon-track examples/alastruey2009/arteries.csv 1 27 .5 .2 results/thorax --rho 1050 --reflections
```

| 文件 | 含义 |
|---|---|
| `reflections.csv` | 每组在各时刻的前后向穿越次数与带符号压力增益，延迟从发射时刻起算 |
| `components.csv` | 另加 `--drive incident.csv` 时输出每组的前向压、后向压、总压和流量。按 t 逐列求和可重建 `response.csv` |
| `returns.csv` | 仅树状网络输出。每个下游节点一行，往返时间从波经过测点时起算。包括反射系数为零的节点和超出时窗的位置 |
| `report.md` | 输入参数、组数、路径截断、图类型限制和采样信息 |

[C++ 接口](../include/eonwave/tracking.hpp) 通过 `TrackSettings::reflections=true` 启用。可用 `convolve(group.arrivals, trace.probe_z, input, dt)` 单独合成某一组。无需启用 `--paths`。若网络含环，仍可按路径分组，省略需要唯一下游方向的直达往返表。

## 同一时刻的多条路径

当波从某段血管到达节点后沿该血管反向离开，反射次数 `order` 加一。分到另一条血管算透射，包括从一条子支进入另一条子支。入口或末端折返也计入次数。对每次穿越测点，记录累计次数和最近折返的节点、入射边、入射方向。方向相对 CSV 的 from→to 定义。零次组的后三列留空，含环图中绕行后也可能进入零次组。

各组互斥，时延沿用总响应的 1 ps 合并规则。压力和流量有符号，可线性叠加。波强和功率涉及乘积，分组后直接相加会漏掉交叉项。`--via` 可同时使用，按途经节点筛选的集合允许重叠。

以[五段树](../examples/alastruey2009/tree.csv) 第 1 段中点为例，0.758929 s 同时穿越的 6 条后向路径中，1 条只反射了 1 次，2 条反射了 2 次，3 条反射了 5 次。一次反射来自节点 6，入射边 5，压力增益 0.426003。详见[原图与表格的编号差异](tracking.md)。[回归测试](../tests/reflections.py) 从完整路径单独重算这些分组，还检查了等时正负回波相消、反向录入的血管、环路和分组波形叠加。

## 直接返回与可区分性

记导纳 Y = A/(ρc)。在每个沿途分叉，母支为 p，通向目标节点的子支为 d。ΣY 包括节点处所有相邻血管。正向压力透射系数为 2Yp/ΣY，原路返回的透射系数为 2Yd/ΣY。目标节点本身只算一次局部反射，内部节点取 R = 2Y入/ΣY − 1，外部节点采用图文件给定值。

- `distance_m` 只计算测点至目标的单程距离，首段按测点位置截取。`round_trip_s` 为 2Σ(L/c)。
- `outward_gain` 和 `inward_gain` 分别为沿途正向及返回透射系数之积。`sensitivity` 为两者之积 G = Π[4YpYd/(ΣY)²]，单个因子均不超过 1。这里固定沿途几何和导纳。
- `return_gain` 为 GR，相对于经过测点的单位入射压力。要与从入口发射的某条路径比较，还需计入入口到测点的时间和增益。G 描述沿指定路径返回的压力比例，不能当作耗散的能量或实际测得的反射系数。

在[入口往返表](../validation/returns55.csv)中，节点 26 和 27 分别距离入口 23.1 和 25.5 cm，G 为 2.56% 和 46.75%。节点 26 匹配时 R 为 0，首返增益为 0。将其改为 0.5，首返增益变为 0.0127853。节点 49 和 55 因对称几何而有相同往返时间和增益。仅靠该时延无法判定来自哪一侧。分组描述指定网络里的路径，不能从单条实测压力曲线唯一反演所有反射源。

## 独立的 0D 负载与 1D 传播验证

原生程序 [eon-wave-arteries](../native/arteries.cpp) 读取 55 段几何。末端用纯电阻 R₀ = Zc(1+Γ)/(1−Γ)，其中 Zc = ρc/A，−1 < Γ < 1。基准组 28 个末端全部匹配。干预组只将第 26 段的 Γ 设为 0.5，即电阻增至 3 Zc。该选择用于测试已知扰动，未根据输出拟合。

两组均给定峰值 1 mL/s、持续 40 ms 的升余弦流量，密度 1050 kg/m³，零黏度。原生求解器以非线性弹性管壁推进，入口用参考阻抗取 Pb = (P−Pd−Zc Q)/2，Pd = 10000 Pa，Q 沿入口朝下游为正。独立追踪器用线性无损管段，以 Zc Q 为注入波、入口反射系数 +1，满足 Pf = Zc Q + Pb。这里没有用有限体积求解出的前向波作为输入。若改用包含入口再反射的实测 Pf 驱动，应将入口反射系数设为 0。

比较量为干预组 Pb 减去匹配组 Pb。两组共用的反射背景因此抵消。这一差值包含曾受干预影响、最后折返点已改变的路径，不能用“最后在 26 折返”的所有组代替。首返对照只取 `node=26, order=1` 的后向波，路径为 1→2→14→18→26 后原路返回，理论延迟 94.194 ms。该延迟是波头传播时间，与差值波形的峰值时刻不同。

| 原生网格 | 步长 | 首返相对 L² 误差 | 多次反射相对 L² 误差 | 原生峰值 | 原生峰时 |
|---|---:|---:|---:|---:|---:|
| 3703 单元 | 25 µs | 60.44% | 3.71% | 0.08957 Pa | 115.25 ms |
| 7357 单元 | 12.5 µs | 60.86% | 1.22% | 0.09051 Pa | 116.00 ms |

多次反射预测峰值 0.09105 Pa，峰时 115.75 ms。采样率 4000 Hz，逐点对比，同一网格的原生差值 L² 范数作分母，未平移波形或调整振幅。干预组 439 个组的后向压叠加与直接合成的最大差约 5×10⁻¹⁵ Pa。此项只检查程序内部的叠加一致性。[误差表](../validation/returns-check.csv) · [逐点压差](../validation/returns-paired.csv)

树状网络启用分组时预先计算节点到测点的最短传播时间，跳过即使直接返回也会超时的分支。时间剪枝会改变展开计数。振幅阈值会实际改变波形。将阈值从 10⁻⁷ 降至 10⁻⁸ 后，两次预测差值的相对 L² 差为 0.0771%，以后一档为分母。它不能作为所有截断误差的上界。示例为小幅扰动，未验证黏性、强非线性或带记忆的反射边界。带顺应性的 0D RCR 可用[整周期求解](periodic.md)或[非线性 55 段联算](nonlinear.md)。

## 从头复算

按[原生构建说明](nonlinear.md)配置 `build-native`。本地结果使用 EONCardio1D `4381081` 和 EONCardio0D `c0bc32c`。纯电阻通过 1D 末端接口计算。独立 RK4 储库对照仅用于三段分叉算例。普通追踪程序无需链接原生求解库。

```sh
cmake --build build --target eon-track -j2
ctest --test-dir build -R "wave_tracking|reflections" --output-on-failure
cmake --build build-native --target eon-wave-arteries -j2
OMP_NUM_THREADS=1 python3 native/compare.py build-native/eon-wave-arteries build/eon-track results/paired
python3 tools/plot_returns.py results/returns55.svg results/paired
```

[对照脚本](../native/verify_returns.py) 输出 `results/paired/returns-check.csv` 和 `paired.csv`，并保留两个网格的原生解、输入与细阈值的追踪结果。每个输出目录须为新目录。细阈值的路径上限显式设为 3000 万，分组波形文件随组数和采样数增大。绘图脚本默认读取仓库中的验证表，只有绘图需要 Matplotlib。
