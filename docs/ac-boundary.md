# 从管内观测反推下游负载

`eon-wave --separate-ac … --ac-load ID DISTANCE_M` 把测点的压力和流量系数传播到指定的下游截面。距离单位为米，必须是已知的**均匀、无分支、无中间源**管段。两截面之间截面、波速、摩擦和壁材料均保持不变。程序按用户给定的距离计算，不根据波形定位出口。目标截面处估计的是所有下游结构的合成输入阻抗。

![收缩激励幅值和加密网格时两种出口条件下的复反射误差](../validation/ac-boundary.svg)

[分波定义](separation.md) · [C++ 接口](../include/eonwave/separation.hpp) · [传播计算](../src/load.cpp) · [数值验证](../tools/validate_ac_boundary.py) · [中点系数](../validation/ac-boundary-input.csv) · [逐例结果](../validation/ac-boundary.csv)

## 使用方法

```sh
d=examples/womersley
build/eon-wave "$d/tree.csv" "$d/tube41.csv" results/ac-line \
  --rho 1060 --bins 256 --separate-ac .004 --profile womersley \
  --ac-load tube .08 --timing-bound .001
```

可为不同测点重复给出 `--ac-load`。每个测点需同时有 P、Q 列。`ac_loads.csv` 中每一行对应一个正谐波。`distance_m=0` 可直接复核本地输入阻抗，仍要求前向波可辨。阻抗单位为 Pa·s/m³。

| 字段 | 解释 |
|---|---|
| `round_trip_magnitude` | 往返传播后保留的幅值比例。接近零时反推容易放大噪声 |
| `scaled_forward_pa`、`scaled_flow_pa` | 与下文两道门限对应的幅值，均折算为测点处的压力尺度 |
| `reflection_re/im` | 目标截面相对局部复特征阻抗 $Z_c$ 的压力反射系数 |
| `impedance_re/im` | 目标截面的等效阻抗 $Z_L$，实部为电阻，虚部为电抗 |
| `reference_reflection_re/im` | 用树给出的实数 $Z_0=\rho c/A$ 表示同一负载的反射系数 |
| `min/max_reflection` | 指定相对时差范围内，目标截面相对 $Z_c$ 的反射系数模的范围 |
| `min/max_resistance`、`min/max_reactance` | $Z_L$ 两个坐标各自的时差范围。实部与虚部的极值可能出现在不同偏移处 |

上例第二阶反推阻抗为 $(122.22+2.93i)\times10^6$ Pa·s/m³。±1 ms 相对时差使实部落在 $[117.70,126.85]\times10^6$，虚部落在 $[0.51,5.20]\times10^6$。这些区间仅改变 P、Q 相对时间，假定传播距离和材料精确。此例使用有限振幅，出口由时域特征量控制，线性负载换算存在系统差异。

## 传播与可辨性

按 [van den Wijngaard 等（2009）式 2–7](https://link.springer.com/article/10.1007/s11517-008-0387-y) 和正指数时间约定，令 $F,B$ 为[测点的两个方向压力系数](separation.md)，$d$ 为已知距离。正向压力向下游乘 $\exp(-\gamma d)$，反向压力在同一路径上乘 $\exp(+\gamma d)$。给两个下游量同时乘 $\exp(-\gamma d)$ 不改变比值。使用 $E=\exp(-2\gamma d)$，始终避免对正衰减指数求幂。

$$
r_L=\frac{B}{EF},\qquad Z_L=Z_c\frac{EF+B}{EF-B},\qquad
r_0=\frac{(Z_c-Z_0)EF+(Z_c+Z_0)B}{(Z_c+Z_0)EF+(Z_c-Z_0)B}.
$$

- 把测点的数值分辨门限记为 $\eta$。若 $|EF|\le\eta$，反向误差相对入射量可能极大，三项估计均留空。程序仍报告衰减和门限。
- 当 $|EF-B|\le(1+|E|)\eta$，阻抗留空。闭端流量趋近零时，两个压力反射系数仍可接近 1。实参考比的分母另用 $(|Z_c+Z_0||E|+|Z_c-Z_0|)\eta$ 保护。这是分辨率检验，不能替代传感器误差模型。
- 时差范围内任一位置触及相应门限时，该项区间留空，仍可保留满足门限的名义值。相对时差使流量乘 $w=\exp(ix)$。对应的阻抗为 $R=(a+bw)/(c+dw)$，这里的 $a,b,c,d$ 为该分式的系数。令 $K=i(bc-ad)$，则

$$
R'(x)|c+dw|^4=K(\bar c^2w+2\bar c\bar d+\bar d^2/w).
$$

对实部和虚部，分别检查时差区间两端及 $m+u\cos x+v\sin x=0$ 的解。在两驻点靠近时，直接用反余弦可能把两个根合并。用 $\sqrt{u^2+v^2-m^2}=|K|\,||c|^2-|d|^2|$ 和 `atan2` 求角差。[回归测试](../tests/separation.cpp)包括相差约 $2\times10^{-9}$ rad 的两个电阻极值、跨越零流量、闭端、极强衰减和 100 组独立双曲函数传输矩阵扫描。[命令行对照](../tests/separation.py)另用 RCR 负载在入口和中点分别复算 $R_p+R_d/(1+sR_dC)$。

## 为什么时域 RT=0 仍有反向波

本试验采用 [EONCardio1D 的 Womersley 直管](womersley.md#与-1d-速度历史实现交叉检查)。该版本的 `boundaryConditions.cpp` 中，`solveOutletReflection` 设置

$$
u=\frac{1-R_T}{2}(u+I),\qquad I=\frac{1+R_T}{1-R_T}u .
$$

$I$ 为以参考面积为零点的特征量。在静止状态附近，一阶近似 $I=c_0(A-A_0)/A_0$，$p=\rho c_0 I$，$q=A_0 u$。因此 $Z_L=Z_0(1+R_T)/(1-R_T)$。时间历史控制的非定常摩擦使正频率的 $Z_c$ 带相位。在 $R_T=0$ 时，$Z_L=Z_0$ 仍可与 $Z_c$ 不同。[逐频匹配对照](womersley.md)在每阶直接施加 $Z_L=Z_c$。

直管长 0.16 m，半径 4 mm，$c_0=6.143$ m/s。以 [Womersley（1955）的圆管响应](https://doi.org/10.1113/jphysiol.1955.sp005276)独立计算 $J_0,J_1$ 级数和中点反射预测 $r_{\rm mid}=(Z_L-Z_c)\exp(-\gamma L)/(Z_L+Z_c)$。这条预测只需要材料、几何、频率和预设的 $R_T$，计算过程不读中点波形。时域程序用速度历史模态模拟壁摩擦，中点记录按[剪切验证](womersley.md#与-1d-速度历史实现交叉检查)取末拍。

将 $u_{\rm in}=a(0.26\sin x+0.09\sin 2x)$ 作为入口速度，$x=2\pi t/(0.32\,{\rm s})$。两种出口、五档单元数、四档幅值、两种极性共 80 次模拟。在相同网格上对谐波系数取 $(P(a)-P(-a))/2$，流量同理，再分波。配对消去偶次响应，保留高阶奇次效应。只对本例有正负两次独立输入时适用，不能用一拍实验数据直接合成相反极性的第二次试验。

| 出口参数 | 频率 | 理论中点反射系数模 | 21 单元复系数误差 | 321 单元复系数误差 | 321 单元反推 $r_0$ 与输入之差的模 |
|---|---:|---:|---:|---:|---:|
| 0 | 3.125 Hz | 0.054411 | 3.31e−5 | 2.17e−7 | 2.28e−7 |
| 0 | 6.25 Hz | 0.037417 | 9.19e−5 | 6.19e−7 | 6.59e−7 |
| 0.35 | 3.125 Hz | 0.303990 | 9.97e−5 | 5.93e−7 | 6.04e−7 |
| 0.35 | 6.25 Hz | 0.307217 | 3.90e−4 | 1.80e−6 | 1.88e−6 |

表中为 $|a|=1/64$ 配对结果。四组复数误差均随 21、41、81、161、321 单元加密而下降。固定 CFL 时步长也随网格改变。单次原幅值、$R_T=0$、321 单元的第二阶复反射误差仍有 0.02946。单次缩小到 1/64 后为 0.000483，正负配对后为 $6.19\times10^{-7}$。这些差异包括有限振幅、时间步、空间离散、历史模态及文本采样的共同影响，不能由此估计某一种方法单独的收敛阶。

## 复算

```sh
# 使用 160 行已存的前两阶复系数复算分波、阻抗和误差，仅需 Python 3 标准库。
python3 tools/validate_ac_boundary.py build/eon-wave results/ac-replay --check
python3 tools/plot_ac_boundary.py results/ac-replay results/ac-replay/figure.svg

# 重新运行 80 次外部时域求解。需要匹配的求解器、NumPy、SciPy 和 PyYAML。
python3 tools/validate_ac_boundary.py build/eon-wave results/ac-native \
  --solver ../EONCardio1D/build-wom/HREATS-TFBLAB \
  --inputs ../EONCardio1D/input/womersley --check
```

[时域求解器和原输入的 SHA-256](../validation/womersley-sources.sha256)与剪切试验相同。重放脚本先把系数和 41 单元[完整中点记录](../examples/womersley/tube41.csv)的基准例核对，再由前两阶生成一个无混叠的 16 点周期，调用 `eon-wave`。线性分波各频率独立，省略其他频率只会影响全带统计和相对门限。这两个强激励频点均远高于门限。[完整结果表](../validation/ac-boundary.csv)中 `positive` 为正比例输入，`odd` 为极性配对。绘图需要 Matplotlib 和中文字体。
