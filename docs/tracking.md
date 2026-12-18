# 多次反射路径与 55 段动脉验证

本页记录常数端点反射系数下的路径枚举。若末端有顺应性，使用 [`--rcr` 时域追踪](rcr-tracking.md) 计算外周反射及分出口波形。

依据 [Alastruey 等，J Eng Math 64, 331–351 (2009)](https://doi.org/10.1007/s10665-009-9275-1) 第 5 节。[作者公开全文](https://kparker.bg-research.cc.ic.ac.uk/wave_intensity_web/pubs/Alastruey_JEngMath_2009.pdf) 的图 1、图 2 提供拓扑，表 1、表 3 提供几何和波速。[示例文件](../examples/alastruey2009) 采用 SI 单位，半径已换算为面积。55 段网络以 0 表示入口节点，其余节点编号等于其上游血管编号。五段树和八段环路沿用图 2 的节点号。

## 复算

在仓库根目录构建后运行。每个输出目录须为新目录。

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j2
ctest --test-dir build -R wave_tracking --output-on-failure

build/eon-track examples/alastruey2009/tree.csv 1 1 .5 2 results/tree --rho 1050 --floor 0 --paths
build/eon-track examples/alastruey2009/loop.csv 1 1 .5 2 results/loop --rho 1050 --floor 0
build/eon-track examples/alastruey2009/arteries.csv 1 27 .5 .5 results/a55 --rho 1050 --via 5 --paths
```

位置参数依次为图文件、发射边、测量边、沿测量边的相对位置、时窗秒数、输出目录。发射边的起点必须是外部节点。输入列固定如下。

```csv
id,from,to,length_m,area_m2,c_m_s,c_source,r_from,r_to
```

- 每条边可双向传播。图须连通，允许有环。边编号唯一。标识和波速来源使用英文字母、数字、点、下划线、短横线。度为 1 的端点填写压力反射系数，范围为 −1 至 1，内部节点对应列留空。0 为吸收，−1 为定压，+1 为定流。若驱动信号已含入口再反射，发射端设为吸收。
- `--rho` 默认为 1060 kg/m³。论文算例显式指定 1050 kg/m³。`--floor` 默认为 0.001，截去当前绝对压力增益小于或等于阈值的分支，0 保留全部非零项。后续增益可能放大，阈值不能当作总误差上界。环路和长时窗可能产生大量轨迹。`--limit` 默认最多展开 500 万条路径，超出时终止且不写出部分结果。
- `--paths` 保存穿过测点的路径明细，占用额外内存。`--via 5` 仅标记到达测点前已经过节点 5 的路径，每条路径只计一次。同一条路径可能同时途经多个候选节点，逐节点结果存在重叠，不能加总为独立反射源占比。
- [`--reflections`](reflections.md) 按最后折返位置、入射方向与反射次数划分互斥组，给出逐组到达和可选压力、流量波形。在树上另输出全部下游位置相对测点的直接往返量，并跳过时窗内无法到达的分支。
- `--drive incident.csv` 输入两列 `t,pf_pa`，即秒和发射端前向压力扰动（Pa）。要求等间隔，首点之前取零，驱动时长不得超过追踪时窗。可提供预热段消除初始截断影响。程序不滤波，采用线性插值实现分数采样延迟，高频幅相可能发生偏移。原始采集时差未知。

## 如何阅读结果

入射血管 i 的导纳为 Yi = Ai/(ρci)。由节点压力连续和流量守恒，透射压力增益为 2Yi/ΣY，返回同一血管的反射增益为 2Yi/ΣY − 1。每条路径沿途增益相乘，单段传播时间为 L/c，测量段只计到达测点前经过的长度。沿边定义方向的流量为正。

| 文件 | 内容 |
|---|---|
| `impulse.csv` | 按 1 ps 合并到达时刻。前后向计数、带符号压力增益、单位入射压力产生的流量及途经节点子集 |
| `paths.csv` | 启用明细时输出。每行对应一次穿越，`>5` 为顺向经过边 5，`<5` 为逆向 |
| `response.csv` | 提供驱动后输出前后向压力、总压力、流量及指定途经节点的压力贡献 |
| `report.md` | 时窗、路径截断、测点阻抗、逐段波速与来源、采样和相位限制 |

C++ 接口为 [trace_waves 和 convolve](../include/eonwave/tracking.hpp)。该模型假定均匀、无损、线性化血管及常数端点反射系数。频率相关 RCR 负载可使用 [eon-wave --network](network.md)。频域接口目前仅支持树状网络。

## 论文对照和差异

[测试代码](../tests/tracking.py) 另以 25 cm 网格同步推进前后向特征量。两个小网络所有长度都是该网格的整数倍，可逐时间步比较整个 2 s 内的有符号响应，核验器不枚举路径。

- **图 9**。五段树在 0.758929 s 同时到达 6 条后向路径。压力增益按四位小数分别为 0.0023 两条、0.0035 三条、0.4260 一条。树和环路在 1.919643 s 的后向路径数分别为 1494 和 9908。
- **路径编号差异**。原文 §5.2 将 0.426 这条路径写为经边 4。按图 2 和表 3，边 4 长 1.25 m、半径 0.8 mm，算得 0.848214 s 和 0.02226。边 5 长 1.00 m、半径 3.5 mm，路径 1→2→5→5→2→1 才给出 0.758929 s 和 0.42600。测试保留这两个独立结果。
- **总数口径**。以最后一段出发时间不超过 2 s 计数，树和环路分别为 42168 和 467985，最大深度均为 23。论文报告 36929、456553 和 24 代。差异原因尚未确定。验收采用测点波形、同刻路径数和单路径增益，未将全网总数视作复现通过。
- **图 10**。55 段网络外部反射系数全为 0。升主动脉至胸主动脉 II 中点沿 1→2→14→18→27 传播，45.732 ms 首达，增益 1.619895，对应论文约 62% 的增幅。经右颈总动脉出口节点 5 的首条路径在 127.307 ms 到达，增益 0.101541。0.5 s 内共有 1483 次穿越，合并为 857 个到达时刻，其中 355 次穿越经过节点 5。

![55 段模型的合成脉冲及有符号回波](../validation/tracking.svg)

上图使用 40 ms、1 Pa 的升余弦前向脉冲，采样率 2000 Hz，非原文患者数据。下图省略直达波。绿色为同刻合计，橙色为经过节点 5 的子集。可用 Python 和 Matplotlib 重新绘制。

```bash
python3 tools/plot_tracking.py build/eon-track validation/tracking.svg
```

## 原生 EONCardio1D 对照

[求解驱动](../native/arteries.cpp) · [对照脚本](../native/compare.py) · [原生计算日志和结果](https://github.com/saitoasukakawaii/EONWaveAnalysis/actions/runs/49497104506) · [三平台回归](https://github.com/saitoasukakawaii/EONWaveAnalysis/actions/runs/49497448152)

采用相同的 55 段几何及 28 个匹配出口，设零黏度，通过弹性壁参数匹配表中参考波速。入口施加 40 ms、峰值 1 mL/s 的小幅流量脉冲。取入口面前向压力作为追踪器的驱动以包含入口再反射。独立对照量为第 27 段中间单元的压力扰动及流量。时窗 0.2 s，4000 Hz，未滤波，轨迹阈值 10⁻⁵。入口通量状态和已接受单元状态按同一步标记，存在一步以内的离散时差。相对 L2 误差的分母取原生求解波形的 L2 范数。

| 总单元数 | 步长 | 压力相对 L2 | 流量相对 L2 |
|---:|---:|---:|---:|
| 3703 | 25 μs | 1.5055% | 1.4636% |
| 7357 | 12.5 μs | 0.5105% | 0.5021% |

在[原生构建环境](alastruey.md)中增加以下命令。目标目录下的 mesh1 和 mesh2 须不存在。

```bash
cmake --build build-native --target eon-wave-arteries -j2
OMP_NUM_THREADS=1 python3 native/compare.py build-native/eon-wave-arteries build/eon-track results
```

该对照仅评估小扰动下的导管波传播。含 RCR 末端、重建入口和可选黏性阻力的整周期结果见[周期求解与停流验证](periodic.md)。
