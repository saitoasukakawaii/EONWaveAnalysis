# 37 段硅胶管网的压力和流量实测对照

[Boileau 等（2015）](https://doi.org/10.1002/cnm.2732) 的 Benchmark 5 提供八处体外压力和流量观测。本项目在同一入口和末端条件下比较管壁、参考几何和流体摩擦的影响。八点平均相对均方根误差最低的组合是 **固定九次剖面、平均压力下的几何、Voigt 管壁**。压力为 2.50%，流量为 13.35%。胸主动脉 II 的流量误差仍有 24.01%。这些结果仅适用于该硅胶实验和下述比较方法。

[黏弹性与非线性对照](voigt37.md)在同一工况下增加二阶和三阶解，并按 2011 年论文的两个频段分别检查幅值、相位及时间覆盖的影响。

![胸主动脉压力和流量、八处均方根误差](../validation/boileau37.svg)

[公开实验输入和来源](../examples/boileau2015/README.md) · [各测点结果](../validation/boileau37.csv) · [汇总](../validation/boileau37-summary.csv) · [时间敏感性](../validation/boileau37-timing.csv) · [作者 FVM 复评分](../validation/boileau37-fvm.csv)

## 复算

在项目根目录执行。验证使用 Python 标准库和 `eon-periodic`，原始压缩包和外部求解器均可省略。输出目录应为新目录，保留 24 次求解约需 340 MB。省略目录时用临时文件。`--check` 对比已归档的全部逐点指标。

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=ON
cmake --build build --target eon-periodic
python3 tools/validate_boileau37.py build/eon-periodic results/b5 --check
# 可选。绘图需要 Matplotlib、NumPy 和中文字体。
python3 tools/plot_boileau37.py results/b5 results/b5/figure.svg
```

[验证脚本](../tools/validate_boileau37.py)输出 `traces.csv`、`scores.csv`、`summary.csv`、`reference.csv` 和 `timing.csv`。`traces.csv` 中 `p` 为 kPa、`q` 为 mL/s。`scores.csv` 的极值、偏差和 RMSE 用相同单位。偏差取模拟减实验。用下面的命令可单独重算其中一个组合。

```sh
d=results/b5
build/eon-periodic "$d/27/graph.csv" "$d/27/r.csv" "$d/inflow.csv" results/one37 \
  --resistance pure --rho 1050 --mu .0025 --profile 9 --walls "$d/27/walls.csv" \
  --mean-wall 0 --pout 432.6 --bins 20
```

## 按实验时钟比较

若关注同一测点的实测 P、Q 如何分为前向和反向波，见[逐频分波和缺测检验](separation.md#八处体外记录)。本页直接把正向模拟波形与原时间戳上的实验记录比较。

- 按[论文第 3.8、4.5 节与表 IX、X](https://cronfa.swan.ac.uk/Record/cronfa22154/Download/0022154-24062016154300.pdf#page=25)及[补充材料](https://doi.org/10.6084/m9.figshare.1586944.v1)规定的流量，取周期 0.827 s、平均 3.1199 L/min 的 20 项正弦驱动。每周期等距 128 点，保留 DC 和全部 20 个谐波。求解器内部用 SI。
- 保留八个测点的全部 6556 对观测。各点有 797–830 个样本，时间覆盖略有差别。每个实验时刻 $t_i$ 按 $(t_{\rm ini}+t_i)\bmod T$ 投影到公共相位，在该相位直接合成中点的压力和流量。未对实测序列补点、重采样或逐点拟合时差。
- 用八个位置各自的 RMS 百分数作算术平均。压力分母随实测值改变，流量分母固定为该测点实测峰值。另给出每条曲线去均值后的相对 $L^2$ 误差，衡量脉动分量。

$$
e_P=100\sqrt{\frac1n\sum_i\left(\frac{P_i^{\rm sim}-P_i}{P_i}\right)^2},\qquad
e_Q=100\,\frac{\sqrt{\frac1n\sum_i(Q_i^{\rm sim}-Q_i)^2}}{\max_i Q_i}.
$$

- 作者数值结果 `author_fvm` 取已发布 FVM 序列最后一个完整入口周期，在相同相位周期线性插值。与表 X 的 16 个 RMS 百分数相比，最大绝对差为 0.3065 个百分点，位于右胫前动脉压力。原始记录的时长及作者归档的最后时刻限制了完全对齐，例如右胫前动脉指定终点 15.027 s 已超过数值表的 14.999 s。此处明确采用周期延拓，未逐项复现表 X 的最后一位。作者数值解仅用于复核计量方法，各模型都以实验为参照。

## 模型与结果

密度 1050 kg/m³、动力黏度 0.0025 Pa·s、弹性模量 1.2 MPa、参考压和外压 0、流出压 432.6 Pa。按[几何表](../examples/alastruey2011/table2.csv)线性插值半径，用 $c_0^2=2Eh/(3\rho r_0)$ 计算波速，避免使用四舍五入到两位小数的速度。每段使用相同厚度，末端为纯电阻，节点静压连续、流量守恒。Voigt 参数取自 [Alastruey 等（2011）表 2 和式 5](https://pmc.ncbi.nlm.nih.gov/articles/PMC3278302/)，$\tau=\Gamma/(\rho c_0^2\sqrt{A_0})$。几何更新按[平均压力线性化](mean-wall.md)进行，未用测点数据重新估计材料、流阻、输入幅值或时钟。

下表每条血管分 27 片，误差均为百分数。合计检查了两套网格、三种流体摩擦、两种壁模型及两种几何。定常剖面阶数 $m=9$ 对应表 IX，$m=2$ 用于与 Womersley 比较。

| 几何 | 壁 | 摩擦 | 压力 RMS | 流量 RMS | 去均值压力 L² | 去均值流量 L² |
|---|---|---|---:|---:|---:|---:|
| 参考 | 弹性 | m = 9 | 3.63 | 15.43 | 20.85 | 76.71 |
| 参考 | Voigt | m = 9 | 3.22 | 14.14 | 18.10 | 65.02 |
| 平均压力 | 弹性 | m = 9 | 2.76 | 14.88 | 14.78 | 73.31 |
| 平均压力 | Voigt | m = 9 | 2.50 | 13.35 | 12.72 | 60.01 |
| 平均压力 | Voigt | m = 2 | 3.63 | 14.32 | 13.77 | 69.07 |
| 平均压力 | Voigt | Womersley | 3.54 | 13.68 | 12.52 | 64.51 |
| 作者 FVM 复评分 | — | — | 2.77 | 15.05 | 15.05 | 74.49 |

- **稳态阻力影响比较。** $m=2$ 与 [Womersley](womersley.md) 的 DC 阻力均为 $8\pi\mu/A^2$，脚本逐段核对两者收敛后的面积与波速。在这个控制下，加入频率相关摩擦使流量 RMS 从 14.32% 到 13.68%。$m=9$ 的 DC 阻力为 $22\pi\mu/A^2$，改变了平均压力和分流。去均值压力指标与表 X 压力指标给出的排序也不同。
- **局部残差仍很大。** 平均压力、Voigt、$m=9$ 时，胸主动脉 II 的实测流量范围为 −29.50 到 78.97 mL/s，模拟为 −51.76 到 116.60 mL/s。右髂股动脉 II 实测下限为 1.12 mL/s，模拟出现 −1.08 mL/s。左锁骨下动脉 I 压力 RMS 从参考几何、Voigt 壁的 2.26% 上升到 2.95%。[原实验讨论](https://pmc.ncbi.nlm.nih.gov/articles/PMC3278302/)指出流量测量及传感器重定位有不确定性。分叉损失、对流、材料模型和观测误差在这些数据中未被单独辨识。
- **数值与计时敏感性。** 每段从 9 片加至 27 片，所有模型、位置的压力与流量 RMS 变动分别不超过 0.012、0.079 个百分点。所有测点同时在原相位上加 −5、−1、0、1、5 ms 时，平均压力、Voigt、$m=9$ 的流量 RMS 在 12.97%–13.96% 间变化。该范围用于检查时钟敏感性，未作为置信区间或择优校准。
- **适用范围。** 线性模型忽略对流和局部射流损失。以上模型在同一组数据上比较，没有独立留出实验。不可由此推断任一摩擦模型对其他管网或体内测量普遍占优。
