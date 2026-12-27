# 非定常摩擦、末端匹配与壁面剪切应力

压力波传播和截面平均流速到壁面剪切的换算共用一个圆管响应。前者改变求解器的纵向阻抗，后者在已有一拍波形上做后处理。两项功能分别开启，均采用 SI 单位。

![直管中点的有符号壁面剪切、流速与剪切的相位关系、三组网格下的带宽检查](../validation/womersley.svg)

## 复算

在 EONWaveAnalysis 根目录运行。为避免覆盖其他算例，请为各命令指定新输出目录。默认构建只需要 C++20 和 CMake，以下测试只用 Python 3 标准库。

```sh
cmake -S . -B build -DBUILD_TESTING=ON -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel
ctest --test-dir build -R 'womersley|shear|harmonic_graph' --output-on-failure

# 从测点波形重建剪切
d=examples/womersley
build/eon-wave "$d/tree.csv" "$d/tube41.csv" results/tube \
  --rho 1060 --wss .004 --bins 256

# 用同一输入比较完整负载、固定电阻和逐频匹配
d=examples/alastruey2009
python3 "$d/inflow.py" > build/q.csv
build/eon-periodic "$d/arteries.csv" "$d/loads.csv" build/q.csv results/wom55 \
  --rho 1050 --resistance total --bins 120 --mu .004 --profile womersley --match-ac

# 比较三种摩擦和两组管网，回放直管的四个频带
python3 tools/validate_womersley.py build/eon-periodic results/networks
python3 tools/validate_shear.py build/eon-wave results/shear
```

| 入口 | 物理参数与结果 |
|---|---|
| `eon-periodic`、`eon-track --loads`、`eon-infer` | `--mu .004 --profile womersley` 启用非定常流体摩擦。数值型 `--profile m` 保留固定剖面，默认 m = 9。黏度默认为 0，此时两种模型均回到无黏极限。`--wall-time` 和 `--walls` 单独描述管壁材料 |
| `eon-periodic --match-ac` | 额外输出 `matched_ac.csv` 和 `terminal_match.csv`。原有 `full.csv`、`matched.csv` 保持各自的物理含义 |
| `eon-wave --wss MU_PA_S` | 需要正动力黏度，自动开启单拍分析。输出 `shear.csv` 与 `shear_sites.csv`，不改变原有波分离 |
| C++ 库 | 设置 `LinearModel::friction` 或 `Graph::friction` 为 `Friction::womersley`。参见[流体响应](../include/eonwave/impedance.hpp)、[周期求解](../include/eonwave/periodic.hpp)、[图求解](../include/eonwave/graph.hpp)和[剪切接口](../include/eonwave/shear.hpp) |

`eon-periodic --cycles` 使用无黏特征线算法。有损瞬态请使用[卷积求积追踪器](dispersive.md)。`eon-wave` 的常规 P–Q、P–U 分离与 `--network` 保留实数参考阻抗。对同一截面的实测 P、Q 可用 [`--separate-ac`](separation.md) 逐频分波。前向模拟的复数方向波见 `eon-periodic` 的 `propagation.csv` 或有损追踪结果。

## 纵向阻抗从哪里来

[Womersley（1955）的圆管解](https://doi.org/10.1113/jphysiol.1955.sp005276)关联轴向压降、流量和黏性阻力。这里采用正指数合成，周期解中 $s=i\omega$，卷积求积中 $\operatorname{Re}s>0$。取参考半径 $R_0=\sqrt{A_0/\pi}$，密度 $\rho$，动力黏度 $\mu$，$z=R_0\sqrt{s\rho/\mu}$。$I_j$ 为第一类修正贝塞尔函数。

$$
G(s)=\frac{\hat{\tau}_w}{\hat U}
=\frac{\mu}{R_0}\frac{z I_1(z)}{I_2(z)},\qquad
S(s)=\frac{-\partial_x\hat P}{\hat Q}
=\frac{\rho s}{A_0}+\frac{2G(s)}{A_0 R_0}
=\frac{\rho s}{A_0}\frac{I_0(z)}{I_2(z)} .
$$

$G$ 的单位为 Pa·s/m，流体对壁面向下游的作用为正。$S$ 的单位为 Pa·s/m⁴，已包含惯性和稳态阻力。直流时 $G(0)=4\mu/R_0$，$S(0)=8\pi\mu/A_0^2$，与 m = 2 的固定剖面一致。低频展开中 $S$ 的一阶项为 $4\rho s/(3 A_0)$。只把固定剖面的 m 改成 2 无法产生这个相位响应。

在每段线性传输线上，$Y=sA_0/[\rho c_0^2(1+s\tau_w^{\rm wall})]$，$\gamma=\sqrt{SY}$，$Z_c=\gamma/Y$。取向下游衰减的分支。流体项可与[动脉传输线模型中的 $F_{10}$ 因子](https://doi.org/10.1152/ajpheart.00849.2016)互换表达。该文采用分数阶材料，本项目沿用 [Kelvin–Voigt 壁](valve-wall.md)。

[数值实现](../src/impedance.cpp)在 $|z|<64$ 时计算 $zI_1/I_2=4+z^2/(6+z^2/(8+\cdots))$，避免低频相消。大参数用两组去掉公共指数因子的渐近级数之比，避免溢出。参见 NIST DLMF 的[递推式](https://dlmf.nist.gov/10.29.E1)、[连分式](https://dlmf.nist.gov/10.33.E1)、[渐近式](https://dlmf.nist.gov/10.40.E1)和[系数](https://dlmf.nist.gov/10.17.E1)。

## 检查振幅、相位与时域收敛

- [圆管测试](../tests/womersley.cpp)以 $R_0=\rho=\mu=1$ 计算 $H=1/(\pi S)$，核对[原文第 560 页表 3](https://pdodds.w3.uvm.edu/files/papers/others/1955/womersley1955a.pdf#page=8)中 $\alpha=0.5,1,2,3,4,6,8,9.5$ 的 $|H|$ 和 $\epsilon=90^\circ+\arg H$。容差分别为 0.00005 和 0.005°。另验零频、无黏、共轭、复 Laplace 点及 $|z|=64$ 两侧。
- [单管测试](../tests/womersley.py)独立用普通贝塞尔函数 $J_0,J_1$ 的幂级数和双曲函数传输矩阵复核 3、9 Hz 压力、流量和复阻抗。管长 15 cm，半径 1.5 mm，弹性波速 5 m/s，壁时间常数 2 ms，末端为 RCR。对无噪声合成数据，反演找回 $R_d$ 乘 1.3 和 $C$ 乘 0.75，误差限为相对 $10^{-7}$。

下表比较从静息启动的 BDF2 卷积求积第 8 拍与周期解的管中点波形。相对 L² 差异定义为 $\|x-y\|_2/\|y\|_2$，这里 $y$ 为包含均值的周期解。误差同时受有限拍数和时间离散影响。

| 每拍采样数 | 压力 | 流量 |
|---:|---:|---:|
| 128 | 0.09619% | 0.21521% |
| 256 | 0.02409% | 0.05405% |
| 512 | 0.00602% | 0.01353% |

## 有损管中的末端匹配

固定电阻对照取 $Z_0=\rho c_0/A_0$，与[无黏弹性管的匹配条件](https://doi.org/10.1007/s10665-009-9275-1)一致。流体或壁面有损时，正频率的局部反射为 $(Z_0-Z_c)/(Z_0+Z_c)$。`--match-ac` 在每个正频率把末端负载替换为该段的 $Z_c$，并在直流沿用固定电阻对照。C++ 调用 `HarmonicLoads::matched` 时，直流由调用者传入的负载决定。

`terminal_match.csv` 逐出口列出复 $Z_c$、固定电阻反射系数和两种对照的远端后向压力 $(\hat P-Z_c\hat Q)/2$。这里使用归一化双边 Fourier 系数。逐频匹配保留分叉反射。直流约定只用于周期对照，不能直接当作因果瞬态边界。原有 `matched.csv` 仍可用于复算先前结果。

[三种剖面的数据](../validation/womersley-networks.csv)由[管网验证脚本](../tools/validate_womersley.py)生成。两组都取 $\rho=1050$ kg/m³。55 段树采用[2009 年的参数与重建入口](periodic.md)、28 个 RCR、弹性壁和 0.004 Pa·s。37 段采用 [2011 年硅胶管参数](https://pmc.ncbi.nlm.nih.gov/articles/PMC3278302/)、16 个电阻、[逐段 Voigt 壁与合成多频驱动](valve-wall.md)、0.0025 Pa·s。以下列出 Womersley 结果。

| 管网与测点 | 谐波 | 入口交流阻抗相对 m = 2 的 L² 差异 | 固定电阻最大反射系数模 | 逐频匹配最大远端后向压力模 | 两种对照的测点压力 RMS 差 |
|---|---:|---:|---:|---:|---:|
| 55 段，m27 | 1–120 | 27.85% | 0.546 | 1.28 × 10⁻¹³ Pa 以下 | 496.43 Pa |
| 37 段，m24_1 | 1–20 | 6.74% | 0.251 | 9.0 × 10⁻¹⁶ Pa 以下 | 1.85 Pa |

阻抗比较使用完整负载，对所有保留的正频率等权，不按激励幅值加权。后向压力最大值覆盖所有末端和正频率。最后一列比较同一摩擦下的两种匹配条件，均值相同，RMS 差衡量模型选择的影响。此处没有使用实验压力作为真值。

## 从一拍的平均流速恢复剪切

[Muskat 等（2023）](https://doi.org/10.14814/phy2.15628)比较了用平均流速重建脉动剪切的 Womersley 和 Poiseuille 方法。[本实现](../src/shear.cpp)对一个等间隔半开周期做 Fourier 投影。存在面积时用 $U=Q/A(t)$，否则用 $Q/A_0$。`--smooth` 分别对速度和面积做一次周期平滑。两种方法保留相同的直流和正频率，正频率上限为 `min(--bins, floor((N-1)/2))`，排除奈奎斯特分量。为避免放大舍入噪声，忽略模不超过速度峰值绝对值 $10^{-13}$ 倍的归一化双边系数。

令 $U_K$ 为截断后的速度，$R(t)=\sqrt{A(t)/\pi}$，缺少面积时取 $R_0$。两种重建分别为

$$
\tau_{\rm W}(t)=\frac{R_0}{R(t)}\,\mathcal F^{-1}\!\left[G(i\omega)\widehat U_K\right](t),
\qquad \tau_{\rm P}(t)=\frac{4\mu U_K(t)}{R(t)} .
$$

瞬时半径修正沿用 EONCardio1D 的约定。径向扩散时间由参考半径决定，当前半径只修正壁面梯度尺度。`shear.csv` 给出相位时间、半径、截断后的流速及两种有符号应力。`shear_sites.csv` 给出速度来源、截断相对误差、应力均值、时间平均绝对值 TAWSS、极值与[振荡剪切指数 OSI](https://pmc.ncbi.nlm.nih.gov/articles/PMC10669506/) 的轴向形式

$$
\mathrm{TAWSS}=\frac{1}{N}\sum_j|\tau_j|,\qquad
\mathrm{OSI}=\frac12\left(1-\frac{|\sum_j\tau_j|}{\sum_j|\tau_j|}\right).
$$

TAWSS 为零时 OSI 留空，输入速度全零时相对误差留空。高频剪切增益随频率平方根增大。存在噪声、采样不足或首尾不连续时，需要改变带宽复核，流速误差很小并不保证剪切误差也小。该模型假定局部圆管、牛顿流体及充分发展流动，不能分辨弯曲、分叉、狭窄射流产生的三维壁面剪切分布。

### 与 1D 速度历史实现交叉检查

直管长 0.16 m，$R_0=4$ mm，$\rho=1060$ kg/m³，$\mu=0.004$ Pa·s，出口反射系数为零。令 $x=2\pi t/(0.32\,\mathrm{s})$，入口速度为 $0.26\sin x+0.09\sin(2x)$ m/s。以 CFL 0.5 推进 9 拍，取末拍管中点。原生求解器使用 34 个历史模态。对各通道用周期三次样条重采样至 1024 个相位点。为保留文本有效位，流量采用重采样后的 $UA$，与直接重采样的 $Q$ 之差逐点检查至 $2\times10^{-10}$ m³/s。

[41 单元输入](../examples/womersley/tube41.csv)中的 `native_wss_pa` 只供[验证脚本](../tools/validate_shear.py)读取。`eon-wave` 从流量和面积独立重建。以下为 256 个正频率下相对各自时域剪切的 L² 差异，另见[四种带宽的完整数据](../validation/womersley-shear.csv)。

| 单元 | Womersley | Poiseuille | 时域 TAWSS (Pa) | 重建 TAWSS (Pa) | 准稳态 TAWSS (Pa) |
|---:|---:|---:|---:|---:|---:|
| 21 | 0.04001% | 74.50% | 1.78952 | 1.78908 | 0.66531 |
| 41 | 0.01755% | 74.50% | 1.78971 | 1.78955 | 0.66543 |
| 81 | 0.00856% | 74.50% | 1.78975 | 1.78969 | 0.66546 |

41 单元下，1024 个点中有 267 个点的平均流速与时域壁面剪切反向。256 个正频率下，重建剪切与时域参考没有异号采样点。两种实现使用相同的圆管建模假设。以上数值衡量离散实现之间的一致性，不能推断人体血管或实验数据上的误差。

默认回放只使用库内 41 单元输入。要从头生成三组数据，需要启用 Womersley 壁面历史的 EONCardio1D、其 `input/womersley` 目录及 NumPy、SciPy 和 PyYAML。复算脚本会记录求解器与两个原始输入的 SHA-256。参见[本次输入指纹](../validation/womersley-sources.sha256)。绘图需要 Matplotlib 和可用中文字体，只回放 41 单元时图 C 读取已归档的三组比较。

```sh
python3 tools/validate_shear.py build/eon-wave results/three-grids \
  --solver ../EONCardio1D/build-wom/HREATS-TFBLAB \
  --inputs ../EONCardio1D/input/womersley
python3 tools/plot_womersley.py results/shear results/shear/figure.svg
```
