# 瓣口有效反射与黏弹性壁传播

本页给出周期频域方法。从静息状态启动并计算跨拍波形，见[黏弹性管网时域追踪](dispersive.md)。

两个算例分别考察入口边界与管壁材料的作用。55 段网络使用时域特征线和 RCR 负载，37 段硅胶管网络使用周期频域求解和纯阻性负载。两者的驱动、采样和材料不同，不能用两幅图的差值估计黏弹性效应。

![瓣口压力与反射、输入阻抗和髂股动脉中点流量增益](../validation/valve-wall.svg)

## 复算

在仓库根目录运行。前两个脚本仅依赖 Python 3 标准库，绘图需要 Matplotlib。使用新的输出目录。

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j2
ctest --test-dir build --output-on-failure
python3 tools/validate_55.py build/eon-periodic build/eon-wave results/periodic
python3 tools/validate_37.py build/eon-periodic results/periodic/silicone37
python3 tools/plot_valve_wall.py results/periodic results/periodic/valve-wall.svg
```

[55 段结果](../validation/periodic55.json) · [37 段结果](../validation/silicone37.json) · [原始 CSV 与自动验证](https://github.com/saitoasukakawaii/EONWaveAnalysis/actions/workflows/periodic.yml)

## 1. 主动脉入口的有效反射

依据 [Alastruey 等，2009，第 4 节，式 25–29 和图 7](https://doi.org/10.1007/s10665-009-9275-1)。指定的根测点必须位于升主动脉入口，向外周的流量为正，局部采用实数弹性阻抗。测点远离瓣口时还会混入传播时延与途中反射。

```bash
d=results/periodic/baseline
build/eon-wave "$d/tree.csv" "$d/driven.csv" results/inlet --rho 1050 --valve 0
```

`--valve` 后是压力基准（Pa）。C++ 可调用 [valve_reflection](../include/eonwave/valve.hpp)。设 $p=P-P_{ref}$，$Z_0=\rho c_0/A_0$，取

$$
p_f=(p+Z_0Q)/2,\quad p_b=(p-Z_0Q)/2,\quad
q_f=p_f/Z_0,\quad q_b=-p_b/Z_0 .
$$

返回心脏的波是瓣口的入射波。因此

$$
R_v=\frac{p_f}{p_b}=1-\frac{Q}{q_b}=\frac{p}{p_b}-1.
$$

- `valve.csv` 保留固定压力基准下的压力、流量分量及有效比值。常规 `waves.csv` 的相对首样本增量和外周反射方向保持原定义。
- 当 $|p_b|$ 不超过 `--floor` 乘以整段最大 $|p_b|$ 或数值消减阈值时，`rv` 留空。后一个阈值为 $10^{-13}$ 乘以记录中 $|P|, |P_{ref}|, |Z_0Q|$ 的最大值。报告给出阈值和屏蔽数量。无入射波时即使 $Q=0$ 也不能赋值为 1。
- 该比值包含射血驱动，受压力基准影响，可以超过 1。不能据此推断被动能量增益、瓣叶运动或反流病变。对强色散管段应优先检查复阻抗分波。
- 使用与常规分析同步的 P、Q 和可选平滑。计算直接读取时域样本。使用有限谐波重建的 `full.csv` 时，截断振铃可让停流区间出现非零流量。采集数据的相对时差可通过 `--timing-bound` 给出，频谱的相位误差界无法直接用作 $R_v$ 的置信区间。

[55 段复算](periodic.md)使用图 1 的近似驱动、表 1 的面积和波速、表 2 的总阻力解释。启动 10 拍后取 `driven.csv`，原采样率 1 kHz，每步 62.5 μs，未平滑。压力基准 0 Pa。峰值 1.6083 出现在 118 ms，逆流期间最低 0.9016 出现在 319 ms，350 ms 起为 1。与图 7 比较的是变化方向和停流极限，峰值由本算例给出。

## 2. 黏弹性壁频域传播

本节用合成多正弦检验传播。另见同一管网的[实测入口与八处压力和流量](boileau37.md)。

下面以固定剖面写出纵向阻抗 S。`--profile womersley` 提供[频率相关的流体阻抗](womersley.md)，管壁导纳 Y 的定义不变。有损时可用 `--match-ac` 比较固定电阻和逐频吸收的对照。

依据 [Alastruey 等，2011，式 1–5、表 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC3278302/)。令 $a=A-A_0$，在静息参考面积处线性化。以 $e^{i\omega t}$ 为时间约定，得

$$
p=\frac{\rho c_0^2}{A_0}(a+\tau_w\dot a),\qquad
\tau_w=\frac{\varphi}{E}=\frac{\Gamma}{\rho c_0^2\sqrt{A_0}},\qquad
C^*(\omega)=\frac{A_0}{\rho c_0^2(1+i\omega\tau_w)} .
$$

令 $S=2\pi(m+2)\mu/A_0^2+i\omega\rho/A_0$，$Y=i\omega C^*$。传播常数 $k=\sqrt{SY}=\alpha+i\beta$ 取向下游衰减的分支，$Z_c=k/Y$。流体黏度和壁黏性可分别给定。直流只保留流体阻力及外周负载，不用 $k/Y$ 计算零频分波。

- `eon-periodic --wall-time 0.0025` 指定全网默认时间常数，单位秒。默认为 0。`--walls FILE` 读取列名为 `id,wall_time_s` 的逐段覆盖值。不能覆盖虚拟根节点。
- `--resistance pure` 使用两列 `id,r_pa_s_m3` 的正电阻文件。原 `total` 和 `distal` 仍使用三列 RCR 文件。现有 `--cycles` 仅支持无黏流体、弹性壁和 RCR。
- [PeriodicSolution](../include/eonwave/periodic.hpp) 中正频率的每段均有 `propagation`。求解器的 `propagation.csv` 给出每段固有传播量，单程幅值 $e^{-\alpha L}$，展开相位 $-\beta L$，相速 $\omega/\beta$。相位差以无耗弹性传播为基准，单位 rad。它包含物理色散，不代表采集误差。与 `eon-wave` 根据两站观测估计的同名文件分目录存放。
- `pf_mid` 和 `pb_mid` 的实、虚部按 $(\widehat P\pm Z_c\widehat Q)/2$ 输出，使用复数局部阻抗和归一化双边 Fourier 系数。复阻抗时不能直接套用实阻抗的分波功率公式。原 `matched.csv` 仍使用实数 $\rho c_0/A_0$ 作为末端对照，有损管中可能存在剩余反射。

## 3. 37 段硅胶管与 16 个电阻出口

[参数表](../examples/alastruey2011/table2.csv) 的长度、半径、壁厚、波速、壁黏性参数及末端阻力来自论文表 2。编号沿用原文。`parent` 是本算例重建的上游编号，腹腔干按 18 接 19、22，19 接 20、21 建模。恒截面用一个单元。渐缩段以半径线性变化、$c_0^2r$ 端点插值，在各单元中心计算物性。奇数个单元保证有一个中点位于原血管中央。壁厚保留供核对，计算直接使用表列波速和 $\Gamma$。流体密度 1050 kg/m³，黏度 2.5 mPa·s，速度剖面指数 9。

[验证脚本](../tools/validate_37.py) 在相同输入下分别运行弹性与黏弹性模型。采用 1 s 的合成多正弦信号，平均流量 50 mL/s，1–20 Hz 各频率幅值均为 1 mL/s。采样率 128 Hz，矩形窗保留 DC 与全部 20 个输入谐波，未加滤波。分支采用压力连续、流量守恒，无额外局部损失。以下表格比较同频带内中点流量幅值的二范数比值（黏弹性 / 弹性）。

| 测点编号 | 1–4 Hz | 5–20 Hz |
|---|---:|---:|
| 15 胸主动脉 I | 0.993 | 0.761 |
| 24 左肾动脉 | 1.004 | 0.297 |
| 30 右髂股动脉 III | 0.905 | 0.546 |
| 3 右颈动脉 | 1.022 | 0.488 |

本次 37 个中点在 5–20 Hz 的带内范数均下降。单个频点的变化还受反射干涉影响。`sweep.csv` 保存每个测点逐频的流量增益与全网输入阻抗模值。

以每段渐缩管 27 个单元为数值参考，3、9 个单元的 1–20 Hz 复输入阻抗相对二范数差异分别为 1.508%、0.148%。脚本还从中点波重建上游状态，校验各节点压力连续、流量守恒、末端电阻与单元耗散符号。[独立测试](../tests/valve_wall.py) 用双段传递矩阵校验混合材料下的压力、流量与相位。

这里未采用原实验泵流量和同步实测波形，求解采用线性分段管模型。不能将上述差异解释为论文的实验误差，也未复现原非线性间断 Galerkin 求解器。
