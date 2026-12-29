# 在实测时刻比较周期模型

`eon-periodic --observations FILE.csv` 把中点解直接合成到各处观测时刻。用 `--fit-bins J` 分析幅值和相位，`--clock-bound S` 检查共同的时间偏差是否会改变多个模型的排序，`--observation-changes` 定位哪些谐波让整拍误差增加或降低。观测处理不改变入口、管壁、末端负载或解出的谐波。

## 运行

[37 段硅胶管网](voigt37.md)的八处原始数据已随项目提供。下面第一条命令需要 NumPy，会生成两种管壁的全部复算输入并校验，第二条单独演示 C++ 程序，不依赖 Python。输出目录均须尚不存在。

```sh
python3 tools/validate_voigt_spectra.py build/eon-periodic results/observed
d=results/observed/27
build/eon-periodic "$d/graph.csv" "$d/r.csv" results/observed/inflow.csv results/compare \
  --resistance pure --rho 1050 --mu .0025 --profile 9 --pout 432.6 \
  --mean-wall 0 --walls "$d/walls.csv" --third-order --drive-bins 20 --bins 60 \
  --sites "$d/sites.csv" --observations "$d/observations.csv" --fit-bins 20 --clock-bound .005 \
  --observation-changes
```

在第二条命令中加入 [`--harmonic-balance`](harmonic-balance.md)，即可在所有观测表中增加 `balance` 模型。比较时各模型共用同一入口、采样位置和观测时钟。参见[八站流量与压力对照](balance-validation.md#b5-硅胶管网的八处实测)。

**输入表**固定为 `id,t,p_pa,q_m3_s`。每行可以只有压力或流量，缺少的一项留空。`id` 为管段编号，取该段中点，`root` 表示入口。`t` 为秒，与入口文件使用同一时基。每个位置的每个通道各自按时间严格递增，允许跨过周期边界，允许各站、P 和 Q 在不同时间采样。保留全部记录，含重复覆盖的相位。`--sites` 只筛选常规波形输出，观测表可指定树上的任何站点。如下为格式示例

```csv
id,t,p_pa,q_m3_s
root,4.000,12200,0.000043
root,4.003,12320,
root,4.004,,0.000044
```

只给 `--observations` 时，不需要从稀疏实测波形估计谐波。模型在相对入口首时刻 $t_0$ 的每个 $t_i$ 计算
$Y_0+2\operatorname{Re}\sum_{h=1}^{H}Y_h\exp(i2\pi h(t_i-t_0)/T)$。
`--drive-bins` 为模型入口上限，`--bins` 为模型响应上限 $H$，`--fit-bins` 为观测拟合上限 $J$。无论 $J$ 取何值，时域评分都使用模型保留的全部谐波。

| 文件 | 读法 |
|---|---|
| `observation_traces.csv` | 按站点、通道、模型列出原始时刻、实测、模拟和模拟减实测。压力 Pa，流量 m³/s |
| `observation_scores.csv` | 样本数、周期、最大循环采样间隔、设计矩阵条件数上界、拟合残差 RMS、基频阈值、偏差、RMSE、整拍相对 RMS 及去均值相对 L² |
| `observation_modes.csv` | $J>0$ 时输出。实测拟合和模拟的双边 Fourier 系数，含直流。SI 单位 |
| `observation_bands.csv` | $J>0$ 时输出。给出 1 到 $J$ 次，并在覆盖时列 1–5、5–20 两个频段。每个区间含两端，同一区间只出现一次 |
| `observation_clock.csv` | 指定时差范围时输出。`site` 逐站，`mean` 为同一物理量各站 RMS 百分数的算术平均。`reference` 留空为绝对评分，有值为 `model` 减 `reference` 的百分点差 |
| `observation_changes.csv` | 指定 `--observation-changes` 且至少计算了两个模型时输出。按原时刻分解每对模型的 RMSE 差与 RMS 百分点差，含直流及全部响应阶数 |

整拍 RMS 百分数按 [Boileau 等（2015）第 3.8 节](https://doi.org/10.1002/cnm.2732)的[压力逐样本、流量峰值分母](boileau37.md#按实验时钟比较)计算。任一压力非正或流量峰值非正时相应百分数留空，涉及该通道的时差范围省略，组均值不会悄悄剔除该站。常值记录的去均值相对误差留空。

## 哪些谐波改变了整拍误差

按 `id,field,model,reference` 分组，将 `rmse_contribution` 从 0 阶加到 $H$ 阶，得到模型减参照的 RMSE 差，单位为 Pa 或 m³/s。同样求和 `rms_contribution_pp` 得到 `rms_pct` 的百分点差。负值表示降低误差。即使未设 `--fit-bins` 或测量只覆盖部分周期，也可以计算。不对任何一组信号移动时钟。

以 $a,b$ 分别表示模型和参照在实测时刻的预测，$y$ 为观测。令 $\delta_{ih}$ 表示预测差 $a_i-b_i$ 中第 $h$ 次谐波的实数贡献，正频率包括共轭项。定义 $E(a)=\sqrt{\sum_i[w_i(a_i-y_i)]^2/n}$。对 RMSE 取 $w_i=1$，对压力百分数取 $100/y_i$，对流量百分数取 $100/\max y$。由平方差恒等式得到

$$
E(a)-E(b)=\sum_{h=0}^H c_h,\qquad
c_h=\frac{\sum_i w_i^2\delta_{ih}\big[(a_i-y_i)+(b_i-y_i)\big]}
{n[E(a)+E(b)]}.
$$

这里保留两条完整残差，在模型和参照之间对称地分配交叉项。此分解可用于不均匀采样和逐时刻压力权重，不依赖谐波在采样点上正交。单项可能与整拍差异号，或比总差的绝对值更大。两组残差均为零时约定各项为零。归一化分母不适用时仅给出原单位的贡献。C++ 接口 [`observation_changes`](../include/eonwave/observation.hpp) 允许两个模型带宽不同，较短的频谱补零。

[八站实测验证](balance-validation.md#b5-硅胶管网的八处实测)独立改变每个谐波，分别计算给参照加上 $\delta_h$ 和从模型中减去 $\delta_h$ 时的平方误差。将 $E(b+\delta_h)^2-E(b)^2$ 与 $E(a)^2-E(a-\delta_h)^2$ 取平均，再除以 $E(a)+E(b)$，核对逐项贡献。它解释的是当前误差指标的变化，不能据此归因某个物理参数。

## 频域拟合

对已知周期，以常数和各频率的正余弦同时拟合全部原始样本。多谐波最小二乘的模型形式可参见 [Baluev（2009）](https://arxiv.org/abs/0811.0907)。这里固定频率，不做周期搜索或显著性检验。拟合 $a_h\cos+b_h\sin$ 得到 $(a_h-i b_h)/2$。谐波幅值误差按 [Alastruey 等（2011）式 11](https://pmc.ncbi.nlm.nih.gov/articles/PMC3278302/)计算。相位加权的 RMS 和幅值 RMS 另列，见[逐频分解](voigt37.md#幅值和相位分开看)。

要求 $0\le J\le H$，每个通道至少有 $2J+1$ 个样本且设计矩阵满列秩。默认 $J=0$，只估计常数。程序用 Householder QR，先去掉观测取值范围的中点，减少大直流对小脉动的影响。用上三角矩阵 $R$ 计算

$$
\kappa_2(X)=\kappa_2(R)\le
B=\sqrt{\|R\|_1\|R\|_\infty\,\|R^{-1}\|_1\|R^{-1}\|_\infty}.
$$

若舍入精度下不能确定满秩，降低 $J$ 或保留纯时域评分。若实测基频系数模不大于 $64\epsilon_{\rm mach} B\max|x_i|$，归一化的频带指标留空。此阈值只处理数值精度，不估计仪器噪声。欠覆盖和非均匀采样会使模型频带以外的内容进入拟合。应结合 `largest_gap_s`、`condition_bound`、`fit_rms`，改变 $J$ 重算。`fit_rms` 衡量原时刻的拟合残差，无法衡量缺测区间里的真实误差。

## 同一偏移下的模型排序

正偏移 $\delta$ 表示在更晚的模型时刻 $t_i+\delta$ 取值，实验记录保持固定。将 `--clock-bound S` 设为 0.005 时，搜索 $[-5,5]$ ms 内的全部共同偏移。一个模型在全组使用同一偏移，比较两模型也使用同一偏移。逐站最优值相加通常会得到过低的组误差。

- 设 $e(x)$ 为 RMS 百分数，$x=2\pi\delta/T$。$e^2(x)$ 是最高 $2H$ 次的三角多项式。程序直接用各采样时刻的权重、实测值和模型系数卷积形成 $c_h$，保留非均匀采样的交叉项。以直接计算的 $e^2(0)$ 为起点，求 $e^2(x)=e^2(0)+2\operatorname{Re}\sum c_h(e^{ihx}-1)$。
- 若残差接近零，上式中的大项相消会使开方结果失准。以补偿求和计算右端，当它不超过 $\sqrt{\epsilon_{\rm mach}}(e^2(0)+4\sum |c_h|)$ 且尺度非零时，回到原始时刻逐点计算移位后的残差再求 RMS。这个切换仅用于数值稳定性。
- 宽度 $w$ 的相位小区间上，平方误差与其端点连线的差不超过 $d=(2\sum h^2 |c_h|)w^2/8$。两端 RMS 为 $a,b$，$u=\min(a,b)$。开方带来的误差不超过 $\sqrt d$，在 $u^2>d$ 时可收紧为 $d/(u+\sqrt{u^2-d})$。平方误差连线开方后与 RMS 连线的最大差为 $(a-b)^2/[4(a+b)]$，两者都为零时取零。
- 按各站的绝对权重累加上述误差，优先细分最可能改变极值的区间。`minimum`、`maximum` 是外界。最小值至多比 `minimum` 高 `min_gap`，最大值至多比 `maximum` 低 `max_gap`。这些量反映搜索的剩余误差，忽略浮点舍入。预算用完后会保留未收紧的界。它们未覆盖周期、参数、采样时间漂移或每站单独的相对时差。

## 八站实测结果

使用每段 27 片、固定九次剖面和 Voigt 壁。下表给出[八站平均的配对差值](../validation/voigt37-clock.csv)，单位为百分点。负值表示前一个模型误差更小。

| 误差差值 | 压力，原时刻 | 压力，±5 ms | 流量，原时刻 | 流量，±5 ms |
|---|---:|---:|---:|---:|
| 二阶减线性 | +0.01593 | −0.01799 至 +0.05489 | +0.25589 | +0.22485 至 +0.28140 |
| 三阶减线性 | +0.00947 | −0.02435 至 +0.04911 | +0.24779 | +0.21586 至 +0.27406 |
| 三阶减二阶 | −0.00646 | −0.00652 至 −0.00578 | −0.00809 | −0.00899 至 −0.00734 |

**三阶与线性的压力排序随时差变化，流量排序保持不变。** 单独看每个流量站点，三阶减线性的下界也都大于零。三阶与二阶的均值差很小，不能把对一个给定时差范围的稳定性理解为独立实验上的优越性。

[NumPy 复核](../tools/observation_b5.py)对两种管壁的 78,672 个模拟读数逐一比对，另用最小二乘奇异值检查[各站条件数](../validation/voigt37-observations.csv)。时差范围另用原始波形直接求导，在 41 个时差点之间搜导数变号并二分，216 组结果相对范围端点最大差小于 $2.5\times 10^{-8}$ 个百分点。独立搜索只用来核对，不保证找全所有极值。

[C++ 接口](../include/eonwave/observation.hpp) · [拟合与时域评分](../src/observation.cpp) · [时差搜索](../src/observation_clock.cpp) · [解析测试](../tests/observation.cpp) · [命令行边界](../tests/observation.py)

```sh
ctest --test-dir build -R 'observation_|voigt37_spectra' --output-on-failure
```
