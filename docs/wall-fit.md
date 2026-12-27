# 单拍压力–面积拟合与壁面黏弹性

给定同步的一拍压力 $P$ 和截面积 $A$，`fit_wall` 估计平方根壁面关系的弹性项与速率项。拟合不依赖流量，也不要求入射波占主导。需要已知参考面积 $A_0$、密度 $\rho$、相对固定的外压和可作周期延拓的信号。若压力与面积的时钟不一致，即使压力残差很小，速率项也可能变号。

## 运行

使用开发版的 [C++ 接口](../include/eonwave/wall.hpp) 或在项目根目录运行下列命令。第一行适用于已有的[单拍信号表](pulse.md)。第二行使用随项目提供的 [26 条 PWDB 记录](../examples/pwdb/README.md)。

```sh
build/eon-wave tree.csv signals.csv build/wall --wall-fit --bins 20 --rho 1060 --timing-bound .001
build/eon-pwdb --pua --bins 20 --timing-bound .001 < examples/pwdb/PUA.csv > build/local.csv
```

- `--wall-fit` 同时开启 `--beat`。主程序每个已测位置都需要 `<id>_mid_p`、`<id>_mid_q`、`<id>_mid_area`，单位依次为 Pa、m³/s、m²。拟合只取 P 和 A，$A_0$ 来自拓扑表 `area_m2`。相邻点等间隔，首尾不重复，至少 16 点。`--smooth` 对原始 P、A 各用一次周期三点平滑，随后取平方根。
- `--bins` 默认为 32，只保留第 1 至 $\min(H,\lfloor(n-1)/2\rfloor)$ 阶。`--timing-bound` 是 P、A 的最大相对时差，单位为秒。省略时不作零时差保证。主程序既有的其他时差诊断仍使用同一声明。
- `wall_fit.csv` 每个测点一行。换算的波速和黏弹时间只作诊断，原波分离仍按拓扑的 `c_m_s` 及[逐频分波](separation.md)中显式给定的 `--wall-time` 或 `--site-walls` 计算。开启拟合不重写这些输入。
- `eon-pwdb --pua` 使用下述专用 500 Hz 表，压力列为 mmHg。该模式与 `--a3` 等纯压力选项互斥，输出还包含[各局部波速窗口及其诊断](local-speed.md)。

## 从壁面方程到回归

[Alastruey 等（2011），式 5](https://pmc.ncbi.nlm.nih.gov/articles/PMC3278302/)使用

$$
P=P_\mathrm{ext}+\frac{\beta}{A_0}(\sqrt{A}-\sqrt{A_0})
    +\frac{\Gamma}{A_0\sqrt{A}}\frac{dA}{dt}.
$$

令 $x=\sqrt A$，由 $\dot A=2x\dot x$ 得 $P=B+Kx+D\dot x$，其中 $K=\beta/A_0$、$D=2\Gamma/A_0$。截距自由，外压和参考面积不能同时由这条回归独立辨识。令 $P_h,X_h,A_h$ 为除以点数后的负指数 DFT 系数，$\omega_h=2\pi h/T$。周期上 $x$ 与 $\dot x$ 正交，剔除 DC 与偶数网格的 Nyquist 项后，保留频带上的最小二乘解为

$$
K=\frac{\sum_h\Re(P_h X_h^*)}{\sum_h|X_h|^2},
\qquad
D=\frac{\sum_h\omega_h\Im(P_h X_h^*)}{\sum_h\omega_h^2|X_h|^2}.
$$

[实现](../src/wall.cpp)先按脉动范围缩放，再对平方根差作有理化，避免大直流偏置抵消小脉动。设 $\bar x$ 是整拍平均平方根面积，各量的定义如下。

| 字段 | 定义与单位 |
|---|---|
| `stiffness_pa_m`、`rate_pa_s_m` | $K$，Pa/m 与 $D$，Pa·s/m |
| `beta_n_m`、`gamma_kg_s` | $KA_0$，N/m 与 $DA_0/2$，kg/s |
| `c_wall_m_s`、`c_operating_m_s` | $\sqrt{K\sqrt{A_0}/(2\rho)}$ 与 $\sqrt{K\bar x/(2\rho)}$，m/s |
| `operating_area_m2` | $\bar x^2$，对应平均直径的面积，m² |
| `min_area_m2`、`max_area_m2`、`reference_position` | 输入拟合的面积范围。参考面积在闭区间内标为 `inside`，低于或高于范围为 `below` 或 `above` |
| `pressure_at_reference_pa` | $\bar P+K(\sqrt{A_0}-\bar x)$，拟合直线在 $A_0$ 且速率为零时的压力，Pa |
| `wall_time_s` | $\tau=D/K=2\Gamma/\beta$，s |
| `pressure_rms_pa`、`residual_rms_pa` | 频带内压力波动和回归残差的 RMS，正频率能量按双边计 |
| `relative_residual` | 上述残差与压力 RMS 之比，无量纲 |
| `loop_work_n` | 带内 $\oint P\,dA=4\pi\sum_h h\Im(P_h A_h^*)$，单位长度管壁每拍的有符号功，J/m 即 N |
| `loop_gamma_kg_s` | $A_0^{3/2}\oint P\,dA/\int_0^T\dot A^2dt$，kg/s，两项均限于同一频带 |

参考压力是给定 $A_0$ 的条件结果。若 $A_0$ 在一拍的观测范围以外，该读数涉及外推。压力通道增加常数时，参考压力同量平移，刚度和黏弹时间保持不变。`min_reference_pressure_pa` 和 `max_reference_pressure_pa` 仅传播时差对斜率的影响。

环功换算采用[Alastruey 等（2012），式 31](https://kclpure.kcl.ac.uk/ws/portalfiles/portal/9291004/Alastruey_et_al_2012_Physical_determining_factors_of_the_arterial_pulse_waveform.pdf#page=14)的小振幅近似，本工具将输入 $A_0$ 当作该近似中的舒张参考面积。若两者不同或截去重要高频，面积环估计与完整的平方根回归可能明显分离，甚至异号。$A$ 与 $\sqrt A$ 在截频后不再严格互为平方。

`wall_status` 区分 `resolved`、`negative_loss`、`nonpositive_stiffness`、`flat_pressure`、`flat_area`、`unresolved_band`。解析失败的量留空。非正或接近数值零的刚度不转为波速或时间。负速率项照实输出，优先检查同步、周期拼接、壁面模型与外压。缺乏压力或面积动态范围时不能由小残差确认参数。

## 相对时钟误差

保持 $A$ 不变，把压力写为 $P(t+s)$，$|s|\leq b$。每一阶互谱旋转 $\omega_h s$。程序分别求旋转圆弧在实轴和虚轴的极值，再逐频相加，构造 $K,D$ 的外包区间。各频率实际共用一个 $s$，故区间可以偏宽。仅在刚度下界明确为正时，才把端点传播到波速和 $\tau$。无界或无法解析的量留空。`min_`、`max_` 表示相对时差引起的界，未包含噪声、几何误差和模型失配。

`probe_shift_s` 取 $b$ 与半周期的较小者。`gamma_lag_kg_s` 和 `gamma_lead_kg_s` 分别直接计算压力取 $P(t-s)$ 与 $P(t+s)$ 时的 $\Gamma$，其中 $s$ 为该试探量。

| `loss_under_timing` | 判据 |
|---|---|
| `positive`、`negative` | 整个外包区间在数值容差之外保持同一符号 |
| `sign_change` | 标称值和两个实际移位值中同时存在显著正值和负值 |
| `uncertain` | 无法以上述两项判定，包含近零值 |
| 空 | 未声明时差或无可用回归 |

[C++ 测试](../tests/wall.cpp)用多谐波解析解检查正负损耗、环功、时间起点、直流、Nyquist 抑制、穷尽频带、不可解析信号和 1,010 组实际移位。[命令行测试](../tests/wall.py)用逐点 DFT 复核两个入口、显式正负时移、平滑和原有 CSV 的兼容性。

## 用弹性算例检查表观黏性

[Boileau 等（2015）公开数值解](../examples/boileau2015/elastic/README.md)含两处直管中点和三处分叉测点，各有六种一维解和一种三维解。[验证程序](../tools/validate_wall_controls.py)取同一方法的压力与径向位移，按 $A=\pi(r_d+\Delta r)^2$ 折算等效圆面积。跨方法的入口相位不参与回归。B4 分叉点使用母段参数。[Xiao 等的模型比较](https://pmc.ncbi.nlm.nih.gov/articles/PMC4337249/)说明了三维变形和一维独立圆截面假设的差别。这里的偏差同时包含模型结构、输出定义和数值精度的影响。

```sh
python3 tools/validate_wall_controls.py build/eon-wave --out build/elastic-wall
python3 tools/validate_wall_controls.py build/eon-wave --check
```

[归档表](../validation/elastic-wall.csv)含 10、40、80 阶共 105 组结果，日常回归读取 40 阶的 35 组。以论文几何计算舒张波速，参考压力为算例给定的舒张压。以下分别列出各组中绝对值最大的量，所在记录未必相同。

| 40 阶数据组 | 记录数 | 波速偏差 (%) | 参考压力偏差 (Pa) | 表观时间 (ms) | 相对残差 (%) |
|---|---:|---:|---:|---:|---:|
| FVM、DCG、LCG、FEM、McC | 25 | 0.0560 | 6.12 | 0.00193 | 0.00440 |
| STM | 5 | 0.0889 | 124.40 | 0.2241 | 0.2252 |
| 三维 | 5 | 1.4212 | 247.30 | 0.0911 | 1.1579 |

B3 的 STM 记录波速仅差 +0.061%，参考压力却高出 124.4 Pa。B4 三维髂动脉中点的参考压力低 247.3 Pa，使用规定刚度时低 330.3 Pa。`fixed_slope_error_pa` 用规定刚度换算，可与重估斜率后的 `reference_error_pa` 对照。设相对时差为半个采样间隔（0.5 ms），三个频带的全部 105 组均能通过移位改变黏性项符号。对这些弹性对照，微小的正时间拟合值不足以证明材料存在耗散。另见[有短段弹性开关的 PWDB](pwdb-speed.md)。
