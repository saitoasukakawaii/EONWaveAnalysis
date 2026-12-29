# 55 段动脉的整周期、启动与停流

增加 `--area` 后，`full.csv` 与 `matched.csv` 同步输出线性管壁的瞬时面积。详见[面积基准、黏弹性相位与局部波速](local-speed.md)。

本页保留原有无黏及固定剖面基准。另见[非定常流体摩擦与逐频匹配](womersley.md)。`--match-ac` 额外输出的 `matched_ac.csv` 也支持 `--area`。

对固定剖面、弹性或 Voigt 壁的单入口树可用 [`--second-order`](second-order.md) 比较对流、截面和分叉动压的二阶影响。原线性输出保持不变。另见 [ADAN56 数值对照](adan56.md)及[37 段实测频谱](voigt37.md)。

[`--third-order`](third-order.md) 另给出三阶累计解及各阶增量，`--drive-bins K` 可单独限制入口频带。参见[九段网络的 68 拍收敛与负载迁移](jcj9.md)。

[`--harmonic-balance`](harmonic-balance.md) 在保留频带内迭代全非线性管树，可单独使用或与二、三阶解一同输出。[独立验证](balance-validation.md)分别检查方程残差、频带、时空网格和实测一致性。

给定独立的压力或流量记录，`--observations FILE.csv` 可[按原时间戳计算误差](observations.md)，支持各站采用不同采样时间。`--fit-bins` 和 `--clock-bound` 分别用于频带比较和共同时间偏移下的模型排序。

若输入截面对应已知参考压，可用 [`--mean-wall PA`](mean-wall.md) 求运行平均压力下的工作点。`--resistance pure` 接受 `id,r_pa_s_m3`，`--resistance explicit` 接受 `id,rp_pa_s_m3,rd_pa_s_m3,c_m3_pa`。后者在 `--cycles` 中也支持非匹配的近端电阻。另见[37 段实验复算](boileau37.md)。

依据 [Alastruey 等（2009），第 2–3 节](https://doi.org/10.1007/s10665-009-9275-1) 实现。可对照[原文](https://kparker.bg-research.cc.ic.ac.uk/wave_intensity_web/pubs/Alastruey_JEngMath_2009.pdf)的图 1、图 3–5、表 1–2 和式 4–5、17–19、24。求解器位于 EONWaveAnalysis，使用线性 1D 血管与 0D RCR 负载。原有的 [EONCardio1D 非线性有限体积对照](tracking.md) 单独保留。

![整周期的导管和外周分量、启动和停止射血](../validation/periodic55.svg)

## 复算本页

默认构建仅依赖 C++20。验证脚本使用 Python 3 标准库，最后一步绘图需要 Matplotlib。使用尚不存在的输出目录。完整验证约写入 165 MiB。

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j2
ctest --test-dir build --output-on-failure
python3 tools/validate_55.py build/eon-periodic build/eon-wave results/periodic
python3 tools/plot_periodic.py results/periodic results/periodic/figure.svg
```

[数值汇总](../validation/periodic55.json) · [独立校验](../tools/validate_55.py) · [自动化结果与原始 CSV](https://github.com/saitoasukakawaii/EONWaveAnalysis/actions/workflows/periodic.yml)

## 选择输出测点

`--sites FILE.csv` 读入单列 `id`，一行一个段 ID，至少一行。自动保留 `root`，也可显式列入一次。未知、空白或重复 ID 会使程序退出。`sites.csv` 按原树顺序记录实际输出的测点。未传入此选项时保留原有全量输出。

```csv
id
AorticArchA
Intercostals
```

该选项限制整拍、启动和停流、传播、谐波、二阶、三阶和谐波平衡波形的写出。完整拓扑、所有末端、工作点、各阶振幅表和逐段功率表仍保留。求解仍覆盖全树，节省的是重建波形的时间及文件大小。要求全树通道配对的后处理应使用未筛选的记录。[测试](../tests/periodic_sites.py)将筛选结果与全量对应列逐项比较。

## 管段两端的波形

`--ends` 将实际负载的线性解写入 `ends.csv`，按树中管段次序逐段输出。`--sites` 同样限制这些行。零长的 `root` 没有端点，至少选一条管段。每行有 `id,t,p_start_pa,q_start_m3_s,p_end_pa,q_end_m3_s`，近端和远端的流量都以顺着管段为正。近端流量由该管自己的前后向波求得，分叉处可直接核对母段远端与各子段近端之和。

`--area` 增加 `area_start_m2,area_end_m2`。线性模型以段中点的平均截面为参考，端点面积的直流分量还包括稳态压降引起的变化，近端增加 $C_A R L\bar Q/2$，远端减去同一项。$C_A=A/(\rho c^2)$，$R$ 为单位长度的稳态阻力。谐波采用该段自己的壁时间常数。原 `full.csv` 的根面积仍沿用第一段的平均参考面积，存在稳态压降时两者的直流分量可不同。端点面积非正会在创建输出目录前报错。

配合 [`--second-order`](second-order.md) 还输出 `second_order_ends.csv`，增加总压列。C++ 中调用 `PeriodicSolution::endpoints(i, area)` 或 `SecondOrderSolution::endpoints(i, area)`。返回的 `SegmentEnds` 含近端 `start`、远端 `end` 两组 `PortSignals`。未请求面积时对应序列为空，线性解的总压序列也留空。见[单管压降和主动脉分叉对照](elastic.md)。

## 输入与假设

- [几何](../examples/alastruey2009/arteries.csv)沿用追踪器的表头。每条边为等截面血管，须按父先子后排列，单入口、连通、无环。波速取表 1。端点追踪系数只接受空值或零。求解时端点由负载表决定。节点满足压力连续、流量守恒。
- [末端参数](../examples/alastruey2009/loads.csv)按表 2 的倍率换算到 SI，列为 `id,r_pa_s_m3,c_m3_pa`。每个出口一行。近端电阻 Rp = ρc/A。命令行必须声明 R 的含义，`--resistance total` 取 Rd = R − Rp，`--resistance distal` 取 Rd = R。两种模式都要求 Rd 与 C 为正。28 个出口共用流出压，本例为 0 Pa。
- [入口](../examples/alastruey2009/inflow.py)是按图 1b 重建的解析近似。以 500 mL/s 正弦脉冲在 0.15 s 达峰，0.30 s 过零，延续至约 −100 mL/s，随后线性回到 0.35 s 的零流量，此后至 1 s 保持为零。对离散均值归一至 93 mL/s。作者逐点数据未取得，波形重建误差未知。可替换为实测的 `t,q_m3_s` 两列 CSV，单位为秒和 m³/s，等间隔，取一个半开周期。
- 原文的数值算例采用无黏性线性方程。基准算例取 ρ = 1050 kg/m³，μ = 0。独立黏性对照使用 μ = 0.004 Pa s、速度剖面指数 γ = 9。该阻力项为准稳态摩擦，不包含频率相关壁面剪切和黏弹性壁。

## 单独调用

```bash
d=examples/alastruey2009
python3 "$d/inflow.py" > build/q.csv
build/eon-periodic "$d/arteries.csv" "$d/loads.csv" build/q.csv results/run55 \
  --rho 1050 --resistance total --bins 120 --cycles 10 --substeps 16
build/eon-wave results/run55/tree.csv results/run55/full.csv results/paired \
  --rho 1050 --matched results/run55/matched.csv 0 --history 1.2743357241394193 0
build/eon-wave results/run55/tree.csv results/run55/driven.csv results/stopped \
  --rho 1050 --distributed results/run55/terminal.csv 9.595031048688808e-9 0 \
  --arrest results/run55/arrest.csv
```

后两条命令的常数来自本例的 `parameters.csv`。修改输入后应使用新计算的 tau_s、ct、pout_pa。黏性对照使用 `--mu .004 --profile 9` 并省略 `--cycles` 与 `--substeps`。

| 文件 | 用途 |
|---|---|
| tree.csv | 每段拆成两个半段，m27 是第 27 段中点，d27 是其远端。root 是实际入口 |
| full.csv、matched.csv | 同一频带、同一入口的 RCR 解和纯 Zc 电阻解。均为一个周期。黏性模式下纯电阻无法精确吸收所有谐波 |
| harmonics.csv | 中点及远端的复压力、复流量、入口阻抗。id 为原始边号或 root |
| parameters.csv、rcr.csv、report.md | 电阻解释、逐端参数、参考顺应性、采样、谐波及相位假设 |
| startup.csv | 逐拍平均压、末采样点压力、平均流量，供检查启动收敛 |
| driven.csv、arrest.csv | 从同一求解状态继续一拍或暂停两拍的入口与各中点波形。后者可直接用于 --arrest |
| terminal.csv | 正常及停流两拍的末端流量，可直接传入 --distributed |

## 两条求解路径

[频域解](../src/periodic.cpp)对入口做矩形窗 DFT。以正指数合成，保留 DC 和指定的正频率，排除奈奎斯特频率。各均匀管段取单位长度的 R = 2π(γ+2)μ/A²、L = ρ/A、C = A/(ρc²)。传播常数为 √((R+iωL)iωC)，负载为 Rp + Rd/(1+iωRdC)。先从叶节点回代入口阻抗，再由入口流量向下游恢复压力和流量。DC 单独按串并联阻力处理。模型阻抗在缺少对应激励时也可计算。谐波截断可能引入振铃，保留的频率没有额外滤波相移。

[时域解](../src/transient.cpp)从静息出发，在无黏性管段内沿两族特征线传播压力增量。各端存储前、后向历史。分数时延和入口均使用线性插值，会有频率相关的数值耗散和相位误差。内部步长不得超过最短传播时间的一半。末端 Rp = Zc 时，给定到达的前向压力 F，电容压力满足一阶常微分方程，平衡值为 2RdF/(Rd+2Zc)，时间常数为 2ZcRdC/(Rd+2Zc)，返回压力为电容压力的一半。各量相对流出压。每步按线性变化的 F 解析积分。停止供流前复制全部特征线和电容状态，两个分支共用同一起点。首样本流量须为零。

本例每拍 1000 点，保留 120 个正频率。时域内部步长 62.5 μs，推进 10 拍后对比第 11 拍与频域周期解。时域解直接使用输入采样，因此相对 L2 差异也包含谐波截断、插值及尚未衰减的启动成分。两者共用几何、波速和末端参数。此比较不等于和原文逐点数据的误差。

## 对照结果及边界

| 设定 | 入口平均压 kPa | 27 段中点峰压 kPa | 27 段峰值流量 mL/s | 参考 RT CT，s |
|---|---:|---:|---:|---:|
| 表中 R 作总电阻，无黏性 | 12.352 | 17.127 | 280.660 | 1.274 |
| 表中 R 作远端电阻，无黏性 | 14.914 | 19.619 | 282.438 | 1.560 |
| 表中 R 作总电阻，有黏性 | 13.642 | 18.667 | 268.447 | 1.274 |

原文报告约 12.5 kPa 和 1.3 s。若直接将表 2 的 R 代入式 18 的远端电阻位置，计算值偏高。以总电阻解释时，两项相对差分别为 −1.19% 与 −1.97%，因此本页将它列为基准，同时保留另一种解释。未调整单个出口参数来拟合论文波形。参考 RT CT 为忽略管内黏性损失的约化值。

- 第 27 段中点的压力和流量峰值分别出现在 251 ms、211 ms，最低流量 −35.75 mL/s。导管峰压 8.014 kPa，外周流量最低 −120.79 mL/s。图 3 只用于核对峰谷范围。
- 第 27 段中点的时频相对 L2 差异分别为压力 0.0203%、流量 0.0468%。入口和 55 个中点中最大差异分别为第 17 段压力 0.0319%、第 5 段流量 0.3222%。
- 第 10 拍结束后暂停射血。两拍内约化历史压力与一维入口压力的最大绝对差为 115.47 Pa。`history_check.csv` 中分布式 W2 和单指数相对同一线性停流解的均方根误差分别为 37.61 Pa 和 89.06 Pa。约化模型忽略管内流动惯性，故该差异包含模型偏差。

本例是依据文献参数的线性模型复算，未进行患者数据验证。与原文的时域离散格式也不同。
