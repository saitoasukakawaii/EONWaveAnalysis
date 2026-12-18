# 非线性末端参数更新与两拍历史压力验证

[0.19 的三出口算例](sparse.md)中，线性模型把第 31 号排在真实变化的第 26 号之前，两套网格都触发了模型失配。0.20 在原始排名之外，用非线性 1D 动脉和 0D RCR 末端直接检验每次参数更新。另从同一管网状态暂停射血两拍，检查历史压力和波强度校正。

模型依据为 [Alastruey 等的 0D–1D 耦合和末端参数估计](https://kclpure.kcl.ac.uk/portal/en/publications/lumped-parameter-outflow-models-for-1-d-blood-flow-simulations-ef/)、[外周反射和历史压力分析](https://doi.org/10.1002/cnm.2602)及 [Willemet 与 Alastruey 的联合波形分析，式 10–17](https://doi.org/10.1007/s10439-014-1087-4)。参见[作者目录](http://haemod.uk/publications)。候选筛选、迭代方法、停止条件与下列扰动试验为本项目的扩展。

![非线性迭代、留出测点与两拍停流验证](../validation/refine20.svg)

## 快速复算

以下命令在仓库根目录执行。每次使用新的结果目录。Python 脚本使用 3.10 及以上版本的标准库，绘图另需 Matplotlib 和中文字体。

```sh
d=examples/alastruey2009
build/eon-infer "$d/arteries.csv" "$d/loads.csv" "$d/sparse1-before.csv" "$d/sparse1-after.csv" \
  "$d/sparse-sensors.csv" initial --sparse 3 --resistance total --rho 1050 --mu .004 --wall-reference 10000
python3 tools/refine55.py build/eon-periodic initial "$d/sparse1-before.csv" "$d/sparse1-after.csv" \
  "$d/sparse-sensors.csv" fit --archive
```

第一条仍返回 model_mismatch。第二条重新计算参数更新并核对已归档的非线性波形。每步必须匹配相应负载，容差为相对 10⁻⁶。若要现场求解，将第二条中的 `--archive` 改为 `--driver path/to/eon-wave-55`。默认每个候选计算一次初值和两次试探，两个候选合计一般需要六次 14 拍求解。`--jobs 2` 可并行评估两组候选。`--history` 可在每次现场求解时额外保存两拍停流数据。

此驱动专用于附带的 55 段算例。两拍为相同重构入口，周期 1 s，每拍 1000 点，原始参考压力 10000 Pa，流出压力为 0 Pa。使用给定的总电阻表和原始几何计算 Rp。采用 ρ = 1050 kg/m³、μ = 0.004 Pa·s、1871 个单元和 50 μs 时间步。原生程序使用 EONCardio1D 4381081 的非线性有限体积网络和内置 0D 三元件 Windkessel，逐个时间步耦合。

## 两组候选如何更新

- **起点**。从 `ranking.csv` 和 `parameters.csv` 取前 `--count` 组，默认 2 组。每组必须包含相同数量的变化末端，最多三个。位置保持固定，Rd、C 同时优化。预设答案及四路留出信号均不进入拟合。
- **目标函数**。比较候选与观测在干预后的压力和流量，保留 DC 和 1–12 Hz，正频率能量乘 2。按测量表中的通道尺度归一。因入口与基线相同，候选和观测的前后变化相减等于比较两种干预后波形。表中相对 L² 残差的分母为观测相对基线的变化范数。
- **近似导数**。在基线平均压力对应的几何 `operating-tree.csv` 上，用 `eon-periodic` 求当前参数的灵敏度。以对数倍率为变量，中心差分步长为 10⁻⁴。显式传入原始 Rp、当前 Rd、C。灵敏度列归一后用带阻尼的最小二乘法提出一步更新，初始阻尼 0.001，各对数倍率步长绝对值不超过 0.25，倍率范围 0.25–4。
- **接受条件**。每次试探都以原始几何做非线性求解，最后两拍的入口压力最大差须小于 0.2 Pa。只在实际残差下降时接受更新。拒绝后保留旧解、步长上限减半、阻尼乘十。默认 `--steps 2`，最多 10 次试探。预测不下降、步长范数小于 10⁻⁸ 或残差范数小于 10⁻¹⁰ 时提前结束。

`iterations.csv` 保存试探与接受标记，`parameters.csv` 记录每步倍率，`shortlist.csv` 只对各组已接受的最佳解排序。rank 沿用初始线性排名。按 rank 和 step 查找 `rankN/loadsK.csv` 可取得对应的总电阻格式负载表。试探可能被拒绝，使用前应核对 accepted。noise_ratio 沿用两拍差的归一化尺度，仅供诊断。程序保留原始模型失配状态，不把候选间的排序自动解释为全网唯一解。

### 验证结果

| 出口组合 | 初始非线性复算 | 更新 1 | 更新 2 | 最终粗网格预测对细网格参考 |
|---|---:|---:|---:|---:|
| 11、31、47 | 17.408% | 2.359% | 2.020% | 2.034% |
| 11、26、47（预设） | 15.240% | 0.839% | 0.085% | 0.300% |

在第 11、26、47 号，设定的 (Rd, C) 倍率依次为 (0.65, 1.35)、(1.28, 0.82)、(1.60, 0.70)，两次更新后的估计分别为 (0.6500, 1.3500)、(1.2799, 0.8181)、(1.6001, 0.7004)。最后一列比较粗网格预测的前后差与独立 3703 单元参考解的前后差，未在细网格上重新拟合。

| 留出测点流量变化的相对 L² 误差 | 第 11 段 | 第 26 段 | 第 47 段 | 第 27 段 |
|---|---:|---:|---:|---:|
| 11、31、47 | 0.633% | 110.219% | 0.884% | 104.628% |
| 11、26、47 | 0.003% | 0.162% | 0.072% | 0.159% |

两组都能拟合 11、47 号附近的流量。独立的 26、27 段更能区分这两种解释。本例无附加噪声，生成与拟合使用同一家族的模型，仅在 3683 个线性候选中对前两名做非线性更新。低残差无法证明其他位置、材料、噪声条件下的定位能力。

[每步残差](../validation/refine-iterations.csv) · [参数变化](../validation/refine-parameters.csv) · [留出测点误差](../validation/refine-held.csv) · [流量变化](../validation/refine-traces.csv)

## 历史压力与波强度

直接用归档的两拍停流数据进行分析。

```sh
a=examples/alastruey2009/history55
build/eon-wave "$a/tree.csv" "$a/full.csv" analysis --rho 1050 --nonlinear --events .01 --bins 12 \
  --distributed "$a/terminal.csv" "$(cat "$a/compliance.txt")" 0 --arrest "$a/arrest.csv"
```

从原生驱动生成同格式数据时，使用 `eon-wave-55 GRAPH LOADS INFLOW NEW_DIR 14 1 --history`。在第 14 拍入口开始射血前，驱动复制 1D 管网的已提交状态、28 个末端的电容压力及上一时刻流量。一份状态继续正常射血一拍，另一份连续两拍入口流量为零。两拍之间不重置。使用的入口波形首点必须为零。归档示例取三处变化的设定负载，保留入口、第 27 段及全部末端流量。

- `terminal.csv` 同时保存正常射血和停止射血时流入末端的流量。总顺应性 CT 按参考几何的 Σ AL/(ρc²) 加 Σ C Rd/(Rp+Rd) 计算。分布式 W2 使用这些末端流量按[既往心搏分析](alastruey.md)的方程积分。W3 储库与超额压力仍输出在 `windkessel3.csv`。
- `--arrest` 读取恰好两拍的 `t,p_pa,q_m3_s`，可含第四列 `max_volume_residual_m3`。时间从零开始，检查采样、起始压力与入口零流量。外部文件还应保证两个分支的全网初态一致。停流压力只用于独立比较。
- `history_check.csv` 含两拍非线性停流压力、W2 历史压力、相同时间常数的单指数压力及偏差。`history_intensity.csv` 含未扣除历史、扣除停流参考、扣除 W2 历史和扣除单指数历史后的入口方向波强度。统一采用 c₀ 和相同的入口速度，首区间置零。仅 `nonlinear.csv` 等弹性分波输出使用瞬时波速，不能混用两套比值。

本例 RT·CT 为 1.41052 s。相对非线性停流压力，两拍均方根误差为单指数 392.71 Pa、分布式 W2 281.46 Pa。独立 RK4 验证 W2 正常射血与历史压力的最大差均小于 10⁻⁷ Pa。W2 与非线性停流的数百帕差异反映模型近似，其中包括固定顺应性、忽略流动惯性等因素，不能用积分精度替代物理验证。

入口后向与前向波强度绝对积分之比，在未扣除历史、扣除单指数、扣除 W2、扣除非线性停流压力时依次为 30.73%、34.51%、34.70%、34.99%。这是同一拍的波强度指标，不是单个出口的反射系数。

[汇总](../validation/arrest-summary.csv) · [两拍压力](../validation/arrest-pressure.csv) · [入口波强度](../validation/arrest-intensity.csv)

## 全部复算

```sh
python3 tools/validate_refine.py build/eon-infer build/eon-periodic build/eon-wave results
python3 tools/plot_refine.py refine.png results
```

第一条默认使用归档的非线性候选波形和停流分支。追加 `--driver path/to/eon-wave-55 --jobs 2` 重新求解候选。用 `--history-case DIR` 指定新生成的原生停流目录。完整原生验证命令见[工作流](../.github/workflows/nonlinear55.yml)。
