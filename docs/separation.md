# 逐频分离压力波与流量波

同一对压力和流量记录，换用不同的局部特征阻抗会改变正向波和反向波，保留频带内的净压力功率应当相同。`eon-wave --separate-ac` 同时报告这两项检查，并给出相对采样时差对分波的影响。仅用于局部小扰动、单周期、同一截面的记录。分量的大小依赖模型，不能仅凭后向压力定位某个反射点。

![硅胶管网八个测点的反向压力与功率分解，以及两处完整记录上的人工缺测实验](../validation/separation.svg)

[文献与公式](#特征阻抗与频域分波) · [共同时间偏差](#所有频率共用一个时差) · [体外观测](#八处体外记录) · [直管边界](ac-boundary.md) · [C++ 接口](../include/eonwave/separation.hpp)

## 最小示例

从项目根目录运行。`tree.csv` 提供截面和波速，信号表中需要 `t` 和成对的 `<id>_mid_p`、`<id>_mid_q` 列。使用 Pa、m³/s 和秒。一个周期等距采样，不重复右端点。记录含多拍时用 `--cycle N` 选择一拍。若无 `cycle` 列，程序按整份表代表一拍计算。

```sh
cmake -S . -B build -DBUILD_TESTING=ON -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel
d=examples/womersley
build/eon-wave "$d/tree.csv" "$d/tube41.csv" results/ac-tube \
  --rho 1060 --bins 256 --separate-ac .004 --profile womersley \
  --timing-bound .001 --wss .004
```

`--separate-ac` 后的数值是动力黏度（Pa·s），默认固定九次剖面。`--profile womersley` 采用[圆管非定常摩擦](womersley.md)。壁面默认弹性，`--wall-time S` 可设 Voigt 时间常数。`--site-walls FILE.csv` 逐行用 `id,wall_time_s` 覆盖，标识符取自信号表对应的树，例如 `root`、`m10_14`。`--separate-ac 0` 配合弹性壁退化为实数参考阻抗。`--wss` 是独立的剪切重建选项。`--smooth` 时两种分波都使用同一组预处理后的 P、Q。原有 `waves.csv`、`spectrum.csv`、`--network`、`--beat` 的约定保持不变。

| 新文件 | 读法 |
|---|---|
| `ac_sites.csv` | 各点 P、Q 均值、前后向压力 RMS、同带宽实阻抗对照、双向功率、相互作用、净功率、截断残差、时差区间 |
| `ac_modes.csv` | 逐阶复阻抗、衰减、相位常数、方向系数、功率、分母门限、复反射系数及其模的时差范围 |
| `ac_waves.csv` | 原时间网格上的四条零均值方向波，以 Pa 和 m³/s 计。重建原通道时各加一次相应均值，截断部分另计 |

上例反向压力 RMS 为 68.26 Pa，同频带实阻抗基线为 42.11 Pa。±1 ms 相对时差给出 53.71–83.10 Pa。这个直管时域算例的出口按局部特征量设 `RT=0`，[小振幅与网格对照](ac-boundary.md)解释为何逐频反向波仍可观测到。

## 特征阻抗与频域分波

分波依据 [Westerhof 等（1972）](https://doi.org/10.1093/cvr/6.6.648) 及 [Westerhof 与 Westerhof（2017）式 1 与第 4 页](https://link.springer.com/content/pdf/10.1016/j.artres.2017.03.001.pdf#page=4) 的逐频方法。频率依赖的传播和反射参见 [van den Wijngaard 等（2009）](https://doi.org/10.1007/s11517-008-0387-y)。采用正指数合成，$s=i2\pi h/T$，正频率传播因子为 $\exp(-\gamma x)$。纵向阻抗 $S$ 取自[流体模型](womersley.md)，$Y$ 为单位长度横向导纳。与前向周期求解共用[分支选择](../src/propagation.hpp)。

$$
Y=\frac{sA}{\rho c^2(1+s\tau)},\quad
\gamma=\sqrt{SY},\quad Z_c=\gamma/Y,\quad
P_f=\frac{P+Z_cQ}{2},\quad P_b=\frac{P-Z_cQ}{2},\quad
Q_f=\frac{P_f}{Z_c},\quad Q_b=-\frac{P_b}{Z_c}.
$$

$P,Q$ 是归一化双边 Fourier 系数，正向流量指向下游。使用 $1\le h\le H=\min(K,\lfloor(N-1)/2\rfloor)$，排除直流和偶数点的 Nyquist。选定频带的反向压力均方为 $2\sum_h |P_{b,h}|^2$。`fixed_*` 用 $Z_0=\rho c/A$ 和完全相同的频带复算。`p_residual_rms_pa`、`q_residual_rms_m3_s` 是去均值样本减方向波之和的 RMS。切勿把方向 RMS 与[常规表](methods.md)相对首样本的增量或峰峰值比混用。

振荡压力与流量的时均乘积为 $\overline{p'q'}$，单位 W。每个正频率用下式分解，再跨频率求和。

$$
2\Re(PQ^*)=2\Re(P_fQ_f^*)+2\Re(P_bQ_b^*)+
  2\Re(P_fQ_b^*+P_bQ_f^*).
$$

最后一项为 `interaction_w`，复数 $Z_c$ 下可正可负。`backward_w` 保留负号。`net_w` 直接按左侧计算，`omitted_w` 等于全带样本交流功率减去 `net_w`。`parseval_error_w` 比较同频带时域重建与频域净功率。这里不计均压与均流乘积、对流动能通量及额外的壁功。

局部压力比 $r=P_b/P_f$ 的模可能大于 1，即使净功率为正。例如选择正实部的负载 $Z_L=0.01\Re(Z_c)-i\Im(Z_c)$，当 $\Im(Z_c)^2>0.01\Re(Z_c)^2$ 时，$|(Z_L-Z_c)/(Z_L+Z_c)|>1$。[单元测试](../tests/separation.cpp)给出数值例。判断返还功率需检查相互作用项，不能直接把 $|r|^2$ 当成净返回比例。

## 所有频率共用一个时差

时间对齐是压力、流量联合分析的实际限制，参见 [Mynard 等（2020）图 5 附近的讨论](https://doi.org/10.3389/fphys.2020.01085)。下面的上下界由本项目推导。`--timing-bound D` 允许整个流量通道相对压力平移 $|\delta|\le D$。不搜索最佳对齐，不估计传感器相位响应。未声明时差时范围留空，显式输入 0 则范围退化为单点。

给定任一谐波，令 $a=|P|$，$b=|Z_cQ|$，$\theta$ 为两者相位差折返到 $[-\pi,\pi]$ 后的绝对值。若 $a,b>0$，有

$$
|r|^2 = \frac{(a-b)^2+4ab\sin^2(\theta/2)}
                    {(a-b)^2+4ab\cos^2(\theta/2)}.
$$

这在 $[0,\pi]$ 单调不减，因此用 $\max(0,\theta-\omega D)$ 和 $\min(\pi,\theta+\omega D)$ 可求逐频极值。门限取 $10^{-13}(\|p\|_\infty+|Z_c|\|q\|_\infty)$ 与 `--floor` 乘 $\max(\mathrm{pp}(p),|Z_c|\mathrm{pp}(q))$ 的较大值，$\mathrm{pp}$ 表示峰峰值。名义前向系数未超过门限时反射系数留空。只要某个允许的时移能使其降至门限，时差区间就留空。门限控制数值除法，不能代替信噪比。

整拍的各阶不能各自选时移。令 $x=2\pi\delta/T$，$V_h=Z_{c,h} Q_h$。反向和前向压力的均方满足

$$
B^2(x)=\tfrac12\sum_h|P_h-V_he^{ihx}|^2,\qquad
F^2(x)+B^2(x)=S_0=\sum_h(|P_h|^2+|V_h|^2).
$$

在 $|x|\le\min(\pi,2\pi D/T)$ 上分别求两个最小值，即可由总和得到两个最大值。两函数二阶导数绝对值均不超过 $M=\sum_h h^2|P_h V_h|$。区间宽度为 $l$ 时，端点线性插值的最大绝对误差不超过 $Ml^2/8$。程序优先二分下界最低的区间，报告外侧 RMS 界，并用实际取样点提供内侧检验。`clock_gap_fraction` 是四个**均方**端点与相应可达值之间的最大误差上界除以 $S_0$，忽略浮点舍入。目标为 $10^{-12}$，每个最小值最多再做 $\min(8192,\lfloor4000000/H\rfloor)$ 次二分。达到上限仍输出外侧界，请结合剩余间隙判断精度。

[解析测试](../tests/separation.cpp)含 $F^2=2+\cos x-\cos^2 x$、$B^2=3-F^2$。各阶反向分量都能单独变为零，公共偏移却保证 $B^2\ge 0.75$。另测 300 组随机单频相位、近消去、无信号和整周期绕回。[独立普通贝塞尔级数测试](../tests/separation.py)合成 3、9 Hz 纯前向波，实常数对照得到 118.64 Pa 反向 RMS，逐频模型低于 $10^{-10}$ Pa。该检验只涉及给定模型、无噪声和正确参数。

## 八处体外记录

[Boileau 等（2015）第 4.5 节与表 IX、X](https://cronfa.swan.ac.uk/Record/cronfa22154/Download/0022154-24062016154300.pdf#page=11) 的 B5 提供同一位置的压力和流量曲线。[实验数据和许可](../examples/boileau2015/README.md)来自[补充数据第 1 版](https://doi.org/10.6084/m9.figshare.1586944.v1)。[前向验证](boileau37.md)检验模型与测量的差距。本节只比较对同一实验数据的分解。归档没有独立测量的方向波，也不能据此确认传感器间的实际延迟。

1. 按原始 `tini_s + local_s` 对 0.827 s 取模，保留全部 6,556 对记录，包括少量约 1 µs 的时间偏差和覆盖重叠。对 P、Q 在同一常数、正余弦设计矩阵上作等权最小二乘，用原采样时刻报告残差。用 128 个等距相位表示有限带宽拟合，送入 `eon-wave`。此处附带的 `ac_sites.csv` 残差只检验该拟合的离散重建。
2. 以入口的 20 阶带宽为主，另比较 10、40 阶。用每段 27 片、九次剖面、平均压力下的几何和 [Alastruey 等（2011）](https://doi.org/10.1016/j.jbiomech.2011.05.041) 的 Voigt 壁时间常数。固定截面及波速比较局部阻抗，另设 `unloaded9` 单独改变几何与波速。所有参数来自管网模型，未按分波结果调整。
3. 以 ±1、±5 ms 作相对时差敏感性检验。逐点扫描 513 个共同偏移，独立检查输出是否包住样本且不超出扫描插值误差。另对同一管网的模拟波形重新分波，8 点、20 阶、两个方向的复压力与 `eon-periodic` 中点场最大差约 $5.3\times10^{-13}$ Pa。两个程序共用传播关系，另用显式阻抗和 SciPy 的 `jve` 检验频率响应。

| 20 阶，8 个测点等权平均 | 前向 RMS（Pa） | 反向 RMS（Pa） |
|---|---:|---:|
| 实常数阻抗 | 993.01 | 802.50 |
| 九次剖面、弹性壁 | 1026.84 | 768.10 |
| 九次剖面、Voigt 壁 | 1026.13 | 768.99 |
| Womersley、Voigt 壁 | 1016.78 | 780.26 |
| 未加载几何、九次剖面、Voigt 壁 | 1065.83 | 746.70 |

右胫前动脉的反向 RMS 从实常数的 938.53 Pa 变为九次剖面加 Voigt 的 852.24 Pa，后者在 ±5 ms 下为 848.53–858.13 Pa。左锁骨下动脉 I 的前向、反向、相互作用功率依次为 +6.836、−4.757、−0.760 mW，净交流功率 +1.320 mW。忽略相互作用会在这里高估净交流功率约 58%。

脾动脉只有 797 个样本。20 阶增至 40 阶时，设计矩阵条件数从 5.19 升至 38.8，已有样本上的流量相对残差从 3.80% 降到 0.19%。这不足以判断缺口内误差。另在胸主动脉 II 和右胫前动脉各取首个 827 点完整周期，遍历 827 种连续缺 30 点的位置。20 阶下反向 RMS 相对完整拟合的绝对变化，第 95 百分位分别为 0.193% 和 0.207%。缺口内流量 RMSE 除以全拍流量标准差的第 95 百分位达到 7.20% 和 15.39%。这些是两个测点的人工留出结果，不能把相同误差界套用到脾动脉。

[逐点分波](../validation/separation-scores.csv) · [投影与条件数](../validation/separation-fits.csv) · [连续缺测](../validation/separation-gaps.csv) · [复算程序](../tools/validate_separation.py)

```sh
# 投影及缺测检验需要 NumPy。附加 --scipy 可独立核对 Womersley 阻抗。
python3 tools/validate_separation.py build/eon-periodic build/eon-wave results/ac-b5 --check --scipy
# 绘图需要 Matplotlib 和中文字体，也可直接读取 validation 目录。
python3 tools/plot_separation.py results/ac-b5 results/ac-b5/figure.svg
```
