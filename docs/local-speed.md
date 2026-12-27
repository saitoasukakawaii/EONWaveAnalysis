# 局部波速和早期反射

提供同步压力与面积时也可用 [`--wall-fit`](wall-fit.md) 估计频带内的弹性和速率系数。[PWDB 全库比较](pwdb-speed.md)列出本页各方法的误差、样本覆盖和时差敏感性。

[Alastruey 研究组论文目录](http://haemod.uk/publications)中的 [2011 年局部波速研究](https://pmc.ncbi.nlm.nih.gov/articles/PMC3111821/)比较了五种时域估计。这里按式 4–9 实现估计量，用项目已有的 55 段线性树复算，并回放一次原生非线性分叉。原文用了 304 个测点、非线性 1D 方程和另外一套材料与几何参数。这里没有复现原文表 1 的数值。

![局部波速与反射](../validation/speed.svg)

## 从波形开始

每个测点提供同步的 `<id>_mid_p`、`<id>_mid_q` 和可选的 `<id>_mid_area`，单位依次为 Pa、m³/s、m²。需要等间隔、首尾不重复的一拍，至少 16 点。时间以秒计。输入要求见[单周期指南](pulse.md)。已有数据可直接运行下列命令，密度应与模拟所用值一致。

```sh
build/eon-wave tree.csv signals.csv results/beat --beat --rho 1050
```

查看 `results/beat/local_speed.csv` 和 `report.md`。所有估计的单位均为 m/s。没有面积列时，程序沿用 Q/Aref 求速度，仅报告 PU、平方和及早期波强比。恒定面积无法估计含面积变化的波速。提供瞬时面积时，先求 U = Q/A(t)。启用 `--smooth` 时对 P、Q、A 和 U 各做一次周期三点滤波。分波始终使用拓扑声明的 c。

C++ 调用 [analyze_flow_beat](../include/eonwave/pulse.hpp) 可取得 `Beat::area_loops`，原有 `analyze_beat` 接收 P 和 U。缺失或未解析的结果用空的可选值表示。

## 估计量与窗口

下表中斜率 m 为带截距最小二乘回归的斜率。直径由 D = √(4A/π) 得到。

| 输出列 | 自变量 → 因变量 | 估计量 |
|---|---|---|
| `c_pu_m_s` | U → P | m/ρ |
| `c_sos_m_s` | 全周期相邻增量，含末点到首点 | √(ΣΔP² / ΣΔU²)/ρ |
| `c_lndu_m_s` | U → ln D | 1/(2m) |
| `c_qa_m_s` | A → Q | m |
| `c_d2p_m_s` | 舒张晚期 P → A | mean(√A)/√(ρm) |
| `c_d2p_cycle_m_s` | 全周期 P → A | 同上，供弹性壁对照 |
| `c_pu_lndu_mean_m_s` | PU 和 lnDU 均可用 | 两者的算术平均 |

D²P 按原文用全周期平均直径近似 D₀，因而取 mean(√A)。面积对压力的回归与压力对面积的回归在存在滞回时并不互逆。全周期 D²P 的弹性假设不能由高 R² 证明。

- PU、lnDU、QA 共用原有 PU 窗口。在最大上升斜率所在的连续升压段中，使用超过舒张压 10% 至 50% 脉压的点。拟合以压力定位，当前命令行仍要求 P 和 Q 同时存在。
- 舒张晚期在切线波足前后各 10% 周期内定位压力最低点，以此点为末点取 15% 周期的样本，点数向下取整。窗口首尾压降须超过脉压的百万分之一。不能定位波足时不输出晚期估计。
- `early_start_s` 和 `late_start_s` 是相对首样本的时间，配合对应的 `*_points` 可按周期取模复原窗口。各环至少 4 点，斜率为正且 R² ≥ 0.98 才报告波速。可计算时保留 R²。窗口和阈值为本项目的实现选择。
- `early_wi_ratio` 在早期窗口内计算 Σ|ΔI⁻| / ΣΔI⁺。只统计两个端点都在窗口内的区间，使用声明的 c 和 ΔI± = ±(ΔP ± ρcΔU)²/(4ρc)。不足 4 点或正向和不超过双向绝对值之和的 10⁻¹³ 时留空。该比值依赖分波速度与窗口，不能当作独立的末端反射系数。高 R² 与强后向波可同时出现。

## 1D 动脉树与 0D 末端

以下命令使用 Linux 单配置构建目录。Windows 的 MSVC 构建可将程序路径改为 `build/Release/eon-periodic.exe` 与 `build/Release/eon-wave.exe`，并用 Python 3 生成 UTF-8 的流量文件。输出目录需为新路径。

```sh
python3 examples/alastruey2009/inflow.py > build/q.csv
build/eon-periodic examples/alastruey2009/arteries.csv examples/alastruey2009/loads.csv build/q.csv results/elastic --resistance total --rho 1050 --mu .004 --bins 120 --area
build/eon-wave results/elastic/tree.csv results/elastic/full.csv results/elastic/analysis --rho 1050 --beat --bins 4
python3 tools/validate_speed.py build/eon-periodic build/eon-wave results/speed
python3 tools/plot_speed.py validation results/figure.svg
```

最后一步仅读取归档表，需 Matplotlib。其余脚本只需 Python 3 标准库。

`--area` 为 [周期求解器](periodic.md) 的可选输出。它将参考面积作为各测点的周期均值，对正频率使用线性 Kelvin–Voigt 管壁关系

$$
\widehat A_k=\frac{A_{ref}}{\rho c^2}\frac{\widehat P_k}{1+i\omega_k\tau_w}.
$$

入口采用第一段管壁参数，包含逐段覆盖的时间常数。零频压力偏置不改变面积。程序对 `full.csv` 及 `matched.csv` 同时合成面积，遇到非正值会报错。启动和停流输出保持原格式。该操作不改变 P、Q 解。线性求解使用固定参考面积，后处理的 Q/A(t) 会引入高阶差异。因此无反射线性对照中 QA 可精确恢复 c，PU 未必精确。

[验证脚本](../tools/validate_speed.py) 使用 [2009 年参数](../examples/alastruey2009)、1 s 周期、1000 Hz、120 次谐波、ρ = 1050 kg/m³、28 个末端。下表的 RMSE 在各自有效测点上计算，单位为 m/s。分母为 1 个入口和 55 个管段中点。

| 组别 | 求解条件 | PU 有效点 | PU RMSE | 晚期 D²P 有效点 | 晚期 D²P RMSE |
|---|---|---:|---:|---:|---:|
| elastic | 弹性壁，μ = 0.004 Pa·s，RCR | 36/56 | 9.275 | 56/56 | 0.0050 |
| terminal_zc | 同上，将所有末端改为纯电阻 ρc/Aref | 44/56 | 4.523 | 56/56 | 0.0053 |
| voigt | 同 elastic，壁时间常数设为 3 ms | 35/56 | 9.187 | 56/56 | 0.0205 |
| junctions | 同 elastic，逐级调整子管面积以匹配前向波 | 26/56 | 3.028 | 56/56 | 0.0013 |
| absorbing | 调整分叉，μ = 0，纯特征电阻末端 | 56/56 | 0.101 | 56/56 | 0.0009 |

分叉调整保持 c 和各子管导纳之比，令 Σ(A子/c子) = A母/c母。RCR 组保持表中总电阻和顺应性，按新面积重算近端阻力。纯电阻匹配在有黏性时仍可能反射。无黏性吸收对照中 QA 最大绝对误差低于 10⁻¹² m/s。

[各方法误差表](../validation/speed55.csv) 另列同组内所有方法均有效的共同测点，跨组的共同测点集合会变化。弹性组共同的 36 点中，PU、lnDU 和两者均值的 RMSE 依次为 9.275、4.249、2.654 m/s。**线性树用压力和给定 c 合成 A，D²P 的低误差仅能检验内部一致性。**

[逐点示例](../validation/speed-sites.csv)中，第 10 段中点的 c 为 14.30 m/s。将 RCR 换成纯特征电阻后，早期波强比从 29.64% 降至 1.65%，PU 从 46.70 降至 18.50 m/s。两个窗口由各自的升压段确定，分别有 67 点和 63 点。这个对照说明局部估计对负载敏感，无法单凭该比值定位反射源。

## 原生非线性分叉回放

采用[既有联算归档](https://github.com/saitoasukakawaii/EONWaveAnalysis/actions/runs/49494243480)中 EONCardio1D 求出的 P、Q、A，另有 EONCardio0D 的 RK4 衰减对照。归档 `native-replay` 的 SHA-256 为 `98a4a1d995ce66d0c14ee751f66a4fdd338681135f6fb538027a23d25964598f`。本轮在本地用新程序重算分析。重新生成输入见[原生驱动](alastruey.md)，随后执行 `python3 native/check.py build/eon-wave results`。回放旧归档时，仅将根目录的 CSV 和 TXT 复制到新目录作为输入，避免已有分析目录重名。

原生模型使用平方根面积管壁关系。按式 2 取 c(mean A) = c₀ (mean A/A₀)^(1/4)，对照零应变 c₀ = 6.63515 m/s。检验脚本逐点核对管壁压力，并从原始 P、Q、A 独立计算早期波强比。[结果表](../validation/native-speed.csv)中波速单位均为 m/s。

| 测点 | c(mean A) | PU | lnDU | QA | PU 与 lnDU 均值 | 晚期 D²P |
|---|---:|---:|---:|---:|---:|---:|
| 入口 | 6.644 | 7.042 | 6.267 | 6.291 | 6.655 | 6.650 |
| 左支 | 6.643 | 8.032 | 5.494 | 5.512 | 6.763 | 6.649 |
| 右支 | 6.643 | 8.378 | 5.267 | 5.284 | 6.823 | 6.649 |

三个测点的晚期 D²P 最大绝对差为 0.00617 m/s。原生模型也采用了相容的弹性管壁关系。这三点不能给出不同壁模型、体外测量或患者数据的精度界限。
