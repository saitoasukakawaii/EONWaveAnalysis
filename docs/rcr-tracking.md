# 0D RCR 末端与 1D 时域波追踪

本页介绍无损管段的特征线算法，适用于树和环路。树状管网若需流体黏性、逐段管壁时间常数或多拍历史，可使用 [`eon-track --loads`](dispersive.md)。

[Alastruey 等（2009）](https://doi.org/10.1007/s10665-009-9275-1) 的表 1、表 2 提供 55 段几何、波速和末端参数。本文参考 [Alastruey、Hunt 与 Weinberg（2014），图 8](https://doi.org/10.1002/cnm.2602) 对末端顺应性与回波平滑的讨论，以及 [Willemet 与 Alastruey（2015）](https://doi.org/10.1007/s10439-014-1087-4) 的导管和外周分解。文献目录见 [Haemod](http://haemod.uk/publications)。

此处用线性特征线与动态末端计算时域回波。按外周反射次数和最后一个出口分别分组，是本项目对上述方法的扩展。下面的脉冲、双网格误差和分组结果均来自本项目的数值实验。

![入口后向压力、第 27 段流量的外周分量和三个出口的反射谱](../validation/rcr55.svg)

## 快速复算

仓库根目录执行下列命令。Windows 多配置构建将程序路径换为 `build/Release/eon-track.exe`。输出目录须为新路径。无需安装外部求解器。

```sh
d=examples/alastruey2009
build/eon-track "$d/arteries.csv" 1 1 0 .5 results/root --rho 1050 --rcr "$d/loads.csv" --resistance total --inflow "$d/pulse40ms.csv" --substeps 8 --reflections
build/eon-track "$d/arteries.csv" 1 27 .5 .5 results/thorax --rho 1050 --rcr "$d/loads.csv" --resistance total --inflow "$d/pulse40ms.csv" --substeps 8 --reflections
```

位置参数沿用[波追踪](tracking.md)，依次给出图、发射边、测量边、测点沿边位置、最长时窗（秒）和输出目录。支持环路与反向录入的非入口血管。流量符号遵循图中 from→to。每个度为 1 的非入口节点必须在图上设置反射系数 0，再按**血管编号**在负载表中指定一个 RCR。中间节点反射系数留空。

| 模式 | CSV 表头 | 计算 |
|---|---|---|
| `--resistance total` | `id,r_pa_s_m3,c_m3_pa` | Rp = Zc，Rd = R − Zc |
| `--resistance distal` | 同上 | Rp = Zc，Rd = R |
| `--resistance explicit` | `id,rp_pa_s_m3,rd_pa_s_m3,c_m3_pa` | 直接指定 Rp、Rd、C，可用不匹配的 Rp |

要求 Rp ≥ 0，Rd > 0，C > 0。压力为相对静息水平的扰动，远端参考压力恒定，各电容初始扰动为零。输入必须等间隔，以下两种驱动任选其一。

- `--inflow` 读取 `t,q_m3_s`。给定流量时，入口前向压 Pf = Zc Q + Pb。程序将图中入口系数 0 或 +1 设为 +1，注入 Zc Q，拒绝其他系数。
- `--drive` 读取 `t,pf_pa`。给定注入前向压时保留图中入口系数。如果输入已经是实测总前向压，入口系数取 0，避免重复计入入口折返。

输出覆盖驱动首点至末点。要观察停流后的迟发回波，需在驱动末尾补零。初始时刻之前取零，建议从静息样本开始。已知整周期输入可另用[周期求解器](periodic.md)对照稳态。

## 如何读表

| 文件 | 物理量 |
|---|---|
| `response.csv` | 注入前向压力、测点前向压、后向压、总压及流量 |
| `peripheral.csv` | 每组给出 Pf、Pb、P、Q。conduit 为吸收出口时的导管波，single 为一次外周反射，repeated 为至少两次，peripheral 为后二者之和 |
| `terminals.csv` | 每个出口的特征阻抗、0D 参数、反射系数高频极限、直流值和反射时间常数 |
| `components.csv` | 启用 `--reflections` 后按最后一次外周反射的出口给出测点贡献。按 t 加总重建 peripheral，另加 conduit 得总波形 |
| `report.md` | 密度、驱动、入口系数、采样、子步和分出口重建误差 |

一次外周反射组包含任意次数的分叉反射和入口折返。这里仅统计 RCR 末端的反射次数。常系数模式的[沿原血管折返次数](reflections.md)采用另一种计数规则。外周反射还有储能释放的连续响应，因此 RCR 模式不生成离散脉冲列表，不能与 `--paths`、`--via`、`--floor` 或 `--limit` 同时使用。分组结果为带符号波形，不能把各组波强、峰值或功率直接相加。

## 方程与离散

1D 管段均匀、无损且无黏性，Zc = ρc/A，Y = 1/Zc。前后向压力各以 L/c 的延时沿管段传播，Q = (Pf − Pb)/Zc。节点处若各支入射压为 Fᵢ，则共同压力 P = 2Σ(YᵢFᵢ)/ΣYᵢ，各支出射压为 P − Fᵢ。

0D 三元件 Windkessel 的负载阻抗为 Z(s) = Rp + Rd/(1 + s Rd C)。消去端口流量后，入射压 F 与返回压 B 满足

```text
Γ(s) = (Z(s) − Zc)/(Z(s) + Zc) = Γ∞ + (Γ₀ − Γ∞)/(1 + s τ)
Γ∞ = (Rp − Zc)/(Rp + Zc)
Γ₀ = (Rp + Rd − Zc)/(Rp + Rd + Zc)
τ  = C / [1/(Rp + Zc) + 1/Rd]
τ dx/dt + x = F
B  = Γ∞ F + (Γ₀ − Γ∞) x
```

匹配 Rp = Zc 使瞬时反射为零，缓慢变化的压力仍有回波。第 26 段的 Γ₀ 为 0.3324，τ 为 124.98 ms。τ 描述以入射压力为输入的反射过程，与孤立电容经 Rd 放电的时间常数 Rd C 不同。

[实现](../src/rcr_tracking.cpp)为每个方向建立循环延时缓冲区。每个采样间隔细分为 N 个子步，默认 1，命令行上限 4096。子步长度 h 不得超过最短管段的传播时间。令 u = h/τ，b = 1 − exp(−u)，a = 1 − b/u。对分段线性 F，精确更新为 xₙ₊₁ = xₙ + b(Fₙ − xₙ) + a(Fₙ₊₁ − Fₙ)。小 u 时用级数避免相消。分数传播延时和驱动均采用线性插值，陡峭波头可能展宽，子步加密无法恢复采样时丢失的频率成分。

先在吸收出口下推进，记录导管波，并从各出口入射压计算本应产生的回波。第二遍只发射这些记录，吸收后续到达末端的波，得到 single。第三遍将各 RCR 完全接入，得到总波形。总波形减去 conduit 和 single 得 repeated。若请求出口明细，依次仅重放第三遍中一个出口发出的全部回波，其他端口及该出口后续入射均吸收，保留分叉与入口散射。每个明细出口增加一次传播，避免显式枚举数量快速增长的路径。

[C++ 入口](../include/eonwave/tracking.hpp) 为 `track_rcr`，输入注入前向压和采样间隔。若直接使用该接口指定流量，调用方将入口系数设成 +1 并传入 Zc Q。

## 验证范围

[测试](../tests/rcr_tracking.py)用单管斜坡解析解核对四个 Rp 值，覆盖零近端电阻、负反射、匹配及正反射。顺应性趋近零时，将结果与 0.14 的常数反射路径枚举逐点对照。另将非对称双支网络的 10 Hz 复响应与独立的输入导纳计算对比，检查两条子支各自的首返时刻，并测试环路、反向边、时间细分、重复反射及参数错误。

[原生对照](../native/arteries.cpp)使用 EONCardio1D 的非线性弹性有限体积模型及 0D 末端接口，ρ = 1050 kg/m³，黏度设为零。两套网格分别为 3703 单元、25 µs 和 7357 单元、12.5 µs。每套网格分别使用 28 个匹配纯电阻和 [28 个 RCR](../examples/alastruey2009/loads.csv)。入口施加[峰值 1 mL/s 的 40 ms 升余弦脉冲](../examples/alastruey2009/pulse40ms.csv)，从静息状态运行 0.5 s。取原生入口面参考阻抗分离的后向压及第 27 段中点单元压、流量。采样率 4000 Hz，共 2000 点，入口面与单元状态的时标可能相差一个求解步。追踪器仅使用给定流量，不拟合时移或幅值。

| 量 | 仅一次外周反射对细网格 | 全部外周反射对粗网格 | 全部外周反射对细网格 | 含导管波的完整信号对细网格 |
|---|---:|---:|---:|---:|
| 入口后向压 | 11.88% | 0.358% | 0.112% | 0.509% |
| 第 27 段压力 | 12.70% | 0.610% | 0.193% | 0.586% |
| 第 27 段流量 | 34.36% | 0.581% | 0.185% | 0.660% |

前三列以对应网格原生 RCR 与匹配解之差为参考，最后一列以原生 RCR 信号为参考。均用逐点差的 L² 范数除以参考信号 L² 范数。追踪器每个采样间隔分别使用 4、8 子步时，三项外周分量的相对 L² 差均小于 0.001%。以上结果只验证该短时小扰动实验。大幅脉动、黏弹性管壁、临床信号和跨心拍历史未在此组实验中检验。

[误差汇总](../validation/rcr-check.csv) · [入口](../validation/rcr-root.csv) · [胸主动脉](../validation/rcr-probe.csv) · [出口系数](../validation/rcr-terminals.csv)

按[原生构建说明](nonlinear.md)准备 EONCardio1D `4381081`、EONCardio0D `c0bc32c` 和 yaml-cpp。此算例的 RCR 通过 1D 库内置的 0D 末端接口推进。单独的 EONCardio0D RK4 对照用于[三段分叉](alastruey.md)。

```sh
cmake --build build-native --target eon-wave-arteries -j2
OMP_NUM_THREADS=1 python3 native/check_rcr.py build-native/eon-wave-arteries build/eon-track results/rcr
python3 tools/plot_rcr.py results/rcr55.svg results/rcr
```

[核验脚本](../native/check_rcr.py)仅用 Python 3 标准库。绘图需要 Matplotlib 及中文字体。省略绘图命令最后的目录参数，可直接使用仓库内的验证表。
