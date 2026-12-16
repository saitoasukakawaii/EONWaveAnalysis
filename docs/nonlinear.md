# 非线性弹性波分离

采用[作者论文目录](http://haemod.uk/publications)收录的 [Willemet 与 Alastruey（2015），式 2、4–9](https://pmc.ncbi.nlm.nih.gov/articles/PMC4286649/)。平方根管壁和局部波速也见 [Alastruey（2011），式 1–3](https://pmc.ncbi.nlm.nih.gov/articles/PMC3111821/)。这里验证离散实现以及两个网格的差异。模型沿用项目的 [2009 年几何、末端参数和近似入口](../examples/alastruey2009)，未逐项复现 2015 年的数值算例。

![55 段原生数值结果](../validation/nonlinear55.svg)

## 直接分析一拍

```sh
eon-wave tree.csv full.csv analysis --rho 1050 --nonlinear --events .01 --bins 4
```

`--nonlinear` 自动启用 `--beat`。[信号约定](pulse.md)要求一个等步长、首尾不重复的完整周期。每个有信号的测点均须提供同步的 P、Q、A，单位为 Pa、m³/s、m²。无测量的分叉节点照常保留。拓扑中的 A₀ 和 c₀ 必须对应同一管壁参考状态，密度由 `--rho` 给出。程序检查 A > 0 和 |U| < c，允许反流。只有压力和流量时，仍可单独使用 `--beat`。

| 输出文件 | 内容 |
|---|---|
| `nonlinear.csv` | 逐点面积、速度、c、U±c、区间波速、管壁压力残差、方向增量、累计 P/U/Q 变化和增量波强 |
| `nonlinear_sites.csv` | c 范围、最大绝对速度比、壁方程残差、前向压力整拍积分、恒波速和瞬时波速的整拍波强比 |
| `nonlinear_events.csv` | 指定 `--events` 时的变波速事件。峰值单位 W/(m²·s²)，时间积分单位 W/(m²·s) |
| `velocity_waves.csv`、`events.csv` | 保留原有恒定 c₀ 的 P–U 分离和事件 |
| `waves.csv` | 保留原有恒定特征阻抗的 P–Q 分离 |

C++ 可先调用 `analyze_flow_beat`，再将得到的 `Beat`、同一时间轴的 A、参考血管和密度传给 [separate_elastic](../include/eonwave/nonlinear.hpp)。用 `wave_events(result.waves, result.dt, .01)` 检测波事件。

## 物理关系和离散约定

令 U = Q/A。管壁压力基准 P₀ 在一个周期内保持恒定。

$$
P-P_0=2\rho c_0^2(\sqrt{A/A_0}-1),\qquad
c=c_0(A/A_0)^{1/4},\qquad \lambda_{f,b}=U\pm c .
$$

在相邻样本间用两端算术均值表示带横线的量。对上述管壁关系有 ΔP/(ρ c̄) = 4Δc，纯行波满足 ΔU = ±4Δc。因此用 c̄ 能在有限采样间隔下保留纯行波的方向。压力用实际输入，管壁预测值只用于一致性检查。

$$
\Delta P_\pm=\tfrac12(\Delta P\pm\rho\bar c\,\Delta U),\qquad
\Delta U_\pm=\pm\Delta P_\pm/(\rho\bar c),\qquad
\Delta I_\pm=\Delta P_\pm\Delta U_\pm .
$$

流量按乘积 Q = AU 离散。这一部分是项目对变面积流量的扩展。管壁割线顺应性 S 采用有理化表达，面积相等时也适用。

$$
S=\frac{A_0(\sqrt{A_i/A_0}+\sqrt{A_{i-1}/A_0})}{2\rho c_0^2},\qquad
\Delta A_\pm=\tfrac12(\Delta A\pm S\rho\bar c\,\Delta U),\qquad
\Delta Q_\pm=\bar A\,\Delta U_\pm+\bar U\,\Delta A_\pm .
$$

当管壁方程成立时 ΔA± = SΔP±。方向增量相加分别还原 ΔP、ΔU、ΔQ 和 ΔPΔU。启用 `--smooth` 时 P、U 和 A 独立进行一次周期对称三点滤波，非线性流量对应滤波后 A 与 U 的乘积。平滑会改变管壁残差。此处基准未滤波。

- 首行的增量跨越上一拍末样本至首样本。累计量以首样本为零，从第二行累加。变波速下闭合 P–U 环的 ∮c dU 可以非零。`pf_cycle_pa` 包含首行增量，保留实际整拍前向压力积分，后向积分与其相反。
- `wall_error_pa` 为测量压力相对首点的变化减去壁方程预测的变化。最大绝对残差同时大于 10⁻⁶ Pa 和脉压的 1% 时报告标星并输出警告。这是软件提示阈值。时变外压、黏弹性、非同步测量和错误的参考状态都可能造成偏差。0.12 的线性 `eon-periodic --area` 采用不同壁方程。
- 整拍波强比用 Σ|ΔI⁻| / ΣΔI⁺，正向和不足双向绝对和的 10⁻¹³ 或两者都为零时留空。与 `local_speed.csv` 的早期窗口比值分开。该比值不代表单处反射系数。两套事件检测以各自整拍的最大绝对方向波强为阈值基准，导数波强为增量波强除以 Δt²。

## 原生 0D 和 1D 验证

[EONCardio1D](https://github.com/saitoasukakawaii/EONCardio1D/tree/4381081507b197c83f1d2dac65d65d39d9007a11) 在每个 CFL 步联立求解非线性有限体积管段和 28 个三元 Windkessel 负载。各末端使用参考特征阻抗作为近端阻力，远端阻力为表中总阻力减去近端阻力，末端流出压为零。0D 负载由 1D 库内部精确推进恒流子步。另一个[三段分叉试验](../native/replay.cpp)同时链接 [EONCardio0D](https://github.com/saitoasukakawaii/EONCardio0D/tree/c0bc32cd84452443c955c084ec110c107826c5c1) 的数值内核，用 RK4 独立核验零入流储库衰减。

55 段取 ρ = 1050 kg/m³，μ = 0.004 Pa·s，参考压力和初始电容压力均为 10000 Pa。泊松比 0.5，h/R₀ = 0.1，取 E = 2ρc₀²(1−0.5²)/0.1。每段网格采用奇数个单元，保证中点采在单元中心。每拍 1 s，入口均值 93 mL/s，在 1 ms 采样点之间线性插值。保存第 14 拍。入口取通量状态，内部取接受步骤后的单元状态，统一用该步起始时刻标记，存在至多一个求解步的时序差。

| 指标 | 粗网格 | 细网格 |
|---|---:|---:|
| 单元数 | 1871 | 3703 |
| 求解步长 | 50 µs | 25 µs |
| 入口平均压（Pa） | 13561.64 | 13561.94 |
| 最后两拍入口压力逐点最大差（Pa） | 0.0366 | 0.0707 |
| 第 27 段整拍变波速波强比 | 36.23% | 35.83% |

[粗网格逐拍记录](../validation/nonlinear55-coarse-beats.csv) · [细网格逐拍记录](../validation/nonlinear55-fine-beats.csv) · [全部测点误差](../validation/nonlinear55.csv) · [三段分叉结果](../validation/nonlinear-bifurcation.csv)

以细网格为分母计算两组同相位原始序列的相对 L² 差，不作平移或去均值。56 个测点中压力最大差 0.0482%（第 51 段），流量 0.770%（第 5 段），波速 0.00594%（第 41 段）。前向和后向波强最大差分别达到 **15.66%（第 10 段）与 8.74%（第 5 段）**。第 10 段前向波强的粗网格绝对峰值低 12.81%，整拍积分低 3.24%。以 110 ms 最大差为中心的 11 个样本贡献了 37.88% 的平方误差。两套网格不足以确定收敛阶。

第 27 段细网格 c 在 4.986 至 5.341 m/s 之间。恒定 c₀ 计算的波强比为 34.74%，改用 c(t) 为 35.83%。同一位置两套网格变波速结果相差 0.39 个百分点。两套网格所有测点的累计压力重建误差均小于 1.3×10⁻¹¹ Pa。该误差只检验代数闭合，无法证明局部波强已经收敛。

## 复算

以下命令使用 Linux 单配置构建和上文两个版本的源码。需 CMake、C++20、Python 3 和 yaml-cpp 0.8。可用 `-DEONCARDIO1D_YAML_SOURCE_DIR=...` 指定本地 yaml-cpp 源码。普通波分析库仍可独立构建。[手动验证工作流](../.github/workflows/nonlinear55.yml) 使用相同的两组网格。

```sh
cmake -S native -B build-native -DCMAKE_BUILD_TYPE=Release -DEON_LEGACY_SST=OFF -DUSE_OpenMP=OFF \
  -DEONCARDIO1D_SOURCE_DIR="$PWD/../EONCardio1D" -DEONCARDIO0D_SOURCE_DIR="$PWD/../EONCardio0D"
cmake --build build-native --target eon-wave-55 eon-wave-replay -j2
python3 examples/alastruey2009/inflow.py > build-native/q.csv
for r in 1 2; do
  dir="results/grid$r"
  build-native/eon-wave-55 examples/alastruey2009/arteries.csv examples/alastruey2009/loads.csv build-native/q.csv "$dir" 14 "$r"
  build-native/wave/eon-wave "$dir/tree.csv" "$dir/full.csv" "$dir/analysis" --rho 1050 --nonlinear --events .01 --bins 4
done
python3 native/check_55.py results/grid1 results/grid2 results/nonlinear55.csv
build-native/eon-wave-replay results/fork
python3 native/check.py build-native/wave/eon-wave results/fork
python3 tools/plot_nonlinear.py results/grid2 results/nonlinear55.svg
```

仅最后一行需要 Matplotlib。每个求解和分析输出目录都应为新路径。
