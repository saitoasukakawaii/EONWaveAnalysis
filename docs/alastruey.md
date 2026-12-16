# 从既往心搏到本周期的波分析

采用 [Alastruey 等，2014，§3.6–3.9](https://doi.org/10.1002/cnm.2602) 的历史压力思路及 [Willemet 与 Alastruey，2015，式 10–23](https://doi.org/10.1007/s10439-014-1087-4) 的联合分解。参见[作者机构存档](https://kclpure.kcl.ac.uk/ws/portalfiles/portal/13559322/2014_Novel_Waveform_Analysis.pdf)。本页的验证采用自建分叉，未复刻论文的整棵动脉树。

## 选择数据和模型

所有选项均自动启用 `--beat`。使用一个等间隔、半开区间的完整心搏，第一点在主动脉开始射血时，至少 16 点。多拍文件用 `--cycle N`。根测点必须是实际入口，不能把任意血管中点的流量当作心输出量。CSV 的 `root_mid_*` 是现有列名约定，原生示例实际在入口面取值。各压力共用同一表压基准。单位为 Pa、m³、s。

| 可用信号 | 选项 | 输出 |
|---|---|---|
| 同步入口 P、Q 和局部 P、Q | `--w3` | `windkessel3.csv` |
| 另有独立确定的时间常数和流出压 | `--history TAU_S POUT_PA` | 加入 `history.csv` |
| 正常射血与暂停射血的末端流量、总顺应性 | `--distributed terminal.csv CT POUT_PA` | 加入 `history.csv` 及 `distributed.csv` |
| 同一入口驱动下的末端匹配复算 | `--matched matched.csv P_REF_PA` | 加入 `conduit.csv`，可与任一历史模型组合 |

后面三项都包含 W3。`--history` 和 `--distributed` 互斥。`--rc` 仍只代表原有的入口两元 Windkessel 模型，独立输出到 `waves.csv`。所有选项都不改变原始压力的频域和脉搏特征分析。C++ 调用见 [alastruey.hpp](../include/eonwave/alastruey.hpp)。

## 计算约定

- **W3，式 14。** 以入口特征阻抗乘延迟后的入口流量作为局部超额压力，储库压力等于实测压力减去超额压力。推荐用 `--arrival left 0.025` 明确指定由波足获得的延迟（秒），可逐站指定。缺省用路径上各段 L/c 之和。仅对入口流量做周期线性插值。分数采样移位可能改变高频增益和相位。传播时间先验和测量同步误差须分开评估。
- **单指数近似。** 令 H(t) = Pout + (Pin(0) − Pout) exp(−t/τ)。该选项省略式 15 的末端流量导数项。τ 由用户输入，程序不从单拍舒张尾段同时拟合 τ 和 Pout。
- **分布参数 W2，式 10–13、15。** 由平均入口压力与平均流量计算 RT = (mean(Pin) − Pout) / mean(Qin)。使用外部给定的总顺应性 CT。正常射血时按下式求解 Pr。暂停射血时令 Qin 为零，将各端 q 换成暂停模拟的流量，得到 H。两者均从 Pin(0) 出发。忽略血管内流动惯性、黏性及非线性，比较原始 1D 解时会有模型偏差。

$$
C_T \dot P_r=Q_{in}-\frac{P_r-P_{out}}{R_T}
+\sum_j \frac{C_j R_{p,j}R_{d,j}}{R_{p,j}+R_{d,j}}\dot q_j.
$$

  相邻采样间假设流量线性，逐区间解析积分。末端贡献直接由流量差计算，导数项对高频噪声仍然敏感。CT 可用 Σ AL/(ρc²) + Σ C Rd/(Rp+Rd) 估计。这里 A、c 按各段空间平均，原生样例采用参考构型。
- **既往心搏与修正波强，式 16–17。** `history_pa` 为 H(t)，`previous_pa` 为 H(t) − H(t+T)，`older_pa` 为 H(t+T) − Pout，`cycle_pa` 为 P − H(t)。分拍归因要求重复心搏。根部保留原始速度，远端按局部平均流量和压差求历史流量，再除以参考面积得到历史速度。总速度优先用 Q/A(t)。分别对原始和扣除历史后的 P、U 求增量波强，正向和反向之和应等于 dP dU。第一行增量为零，避免把非周期的修正量首尾相减。导数乘积为增量乘积除以 Δt²。
- **配对分解，式 18–23。** 保持几何、材料、入口、网格和时间方案相同。另从舒张构型和静息流量开始，将所有末端换为纯电阻 ρc/A。匹配运行的压力减去其静息参考压得到 Pcon，Qcon 为其流量。Pper = P − Pcon，Qper = Q − Qcon。导管方向分量采用 (Pcon ± Zc Qcon)/2，波强用 Qcon/Aref。心源压力采用 W3 超额压，血管源压力为剩余导管压力。给定历史模型后导出 Pper − H。线性叠加近似下可解释这些差值，黏性、分叉和非线性仍能在匹配运行中产生回波。

`report.md` 中的压力占比采用半开周期等权样本和之比。该值有符号且依赖表压零点，不是能量占比。分母为零时留空。

## 末端数据约定

`terminal.csv` 的表头必须为以下形式。

```csv
t,id,rp,rd,c,q,zero_q,zero_next_q
```

每个叶节点在所选时间网格上各有一组按时间递增的行。rp、rd 的单位为 Pa s/m³，c 为末端顺应性（m³/Pa），同一末端各行保持不变。q 为正常模拟流入末端负载的流量。保存同一射血起点的状态，或从同一初值重放到该时刻，再连续暂停两次射血。`zero_q` 和 `zero_next_q` 分别为该续算第一、二拍同一相位的流量。两者之间不得重置状态。末端数据只填所选一拍的时间戳。程序校验叶节点集合、采样、负载和初始末端流量，无法从 CSV 确认全部内部状态一致。该模式禁止周期平滑，避免在停流序列两端串入另一拍。

匹配文件使用主信号相同的列名、时间、周期编号和测点集合。程序在滤波前检查入口流量逐点一致。相同采样和入口波形无法证明其余求解条件一致，需保存两套配置。

## 原生 0D 与 1D 联算

默认构建不需要求解器。原生驱动使用 [EONCardio1D](https://github.com/saitoasukakawaii/EONCardio1D/tree/4381081507b197c83f1d2dac65d65d39d9007a11) 的弹性分叉及 RCR 接口，另用 [EONCardio0D](https://github.com/saitoasukakawaii/EONCardio0D/tree/c0bc32cd84452443c955c084ec110c107826c5c1) 的 RK4 网络独立计算零入流 RC 衰减。后者接口采用 mmHg、mL、s，驱动显式换算为 SI。下方历史分叉基准采用 [1D 旧版 79abab5](https://github.com/saitoasukakawaii/EONCardio1D/tree/79abab57f39701199e73ad7dd7cf038dbd27a8d1)。

在 Ubuntu 24.04 上准备 C++20、CMake、Python 3 和 yaml-cpp 开发包。把两个固定版本的仓库放在本仓库同级目录，执行下列命令。

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j2
ctest --test-dir build --output-on-failure
cmake -S native -B build-native -DCMAKE_BUILD_TYPE=Release -DEON_LEGACY_SST=OFF -DUSE_OpenMP=OFF \
  -DEONCARDIO1D_SOURCE_DIR="$PWD/../EONCardio1D" \
  -DEONCARDIO0D_SOURCE_DIR="$PWD/../EONCardio0D"
cmake --build build-native --target eon-wave-replay -j2
OMP_NUM_THREADS=1 build-native/eon-wave-replay results
python3 native/check.py build/eon-wave results
```

`results` 须为新目录。其中 `analysis/` 是单指数对照，`distributed/` 使用正常及停流流量，两者共享匹配复算。若只想从已生成的数据重算，可改用以下命令。

```bash
build/eon-wave results/tree.csv results/full.csv results/reanalysis \
  --distributed results/terminal.csv "$(cat results/compliance.txt)" 10000 \
  --matched results/matched.csv 10000 --timing-bound 0.000125
```

[原生验证流程](../.github/workflows/replay.yml) 保存原始波形和分析报告。[核验脚本](../native/check.py) 使用独立 RK4 子步核对 W2 和两拍历史压力，并单列简化压力与非线性 1D 停流入口压力的差异。后者包括模型假设与离散化的影响。

## 已记录的分叉基准

[代码 be85545](https://github.com/saitoasukakawaii/EONWaveAnalysis/commit/be85545a67d6eaac25d7c81f88d0b77ef7cae2dc) · [联算日志和原始结果](https://github.com/saitoasukakawaii/EONWaveAnalysis/actions/runs/49494243480) · [跨平台回归](https://github.com/saitoasukakawaii/EONWaveAnalysis/actions/runs/49494243591)

每拍 0.8 s，原生步长 0.125 ms，每 16 步输出一次，采样率 500 Hz。未滤波。入口取通量状态，子支取已接受步的中间单元，标称时间采用该步起点，通道时差界限取一步。弹性壁参考波速由 E、h、R、泊松比及密度计算。RCR 正常组取第 10 拍，匹配组取静息初值后的第一拍，停流组从同一第 10 拍起点连续暂停两拍。停流组和正常组末端初始流量相同。

| 比较 | 最大绝对差（Pa） |
|---|---:|
| 第 9、10 拍入口起始压力 | 1.90 × 10⁻⁸ |
| EONCardio0D RK4 与单指数解 | 2.62 × 10⁻¹⁰ |
| 分布参数 W2 与独立 RK4 | 4.00 × 10⁻¹¹ |
| 含末端修正的两拍历史压力与独立 RK4 | 2.91 × 10⁻¹¹ |
| 同一历史压力与原生 1D 停流入口压力 | 2.003 |

最后一行比较两种物理模型，不能据此推断其他几何、负载或真实受试者的误差范围。前三个测点的匹配结果如下。幅值取逐拍最大绝对值，负载改变引起的差值直接取两次模拟的压力差。

| 测点 | 导管前向峰值（Pa） | 导管后向峰值（Pa） | 改变负载的压力差峰值（Pa） |
|---|---:|---:|---:|
| 入口 | 532.98 | 43.28 | 299.12 |
| 左支 | 460.26 | 21.49 | 293.47 |
| 右支 | 439.79 | 28.35 | 292.82 |
