# 直管窄脉冲与分叉网络的传播时延

[Boileau 等（2015）](https://doi.org/10.1002/cnm.2732)第 4.1 节、表 II 和式 (14)–(15) 给出一根长 10 m 的直管。入口高斯流量仅为 1 mL/s，传播到 9 m 需要约 1.46 s。小振幅有利于检验线性模型，传播时间远长于脉宽，会放大相位误差。

![单脉冲时域解、时间步敏感性及六种公开解](../validation/single_pulse.svg)

## 在时域提取整步时延

在[时域求解器](dispersive.md)的 `--loads` 命令后加 `--shifted-cq`，或设 `DispersiveSettings::shifted_cq=true`。默认保留标准 BDF2 卷积求积。以下命令使用已有的 55 段例子，复算直管见文末。

```sh
d=examples/alastruey2009
build/eon-track "$d/arteries.csv" 1 27 .5 .5 results/shifted \
  --loads "$d/loads.csv" --resistance total --inflow "$d/pulse40ms.csv" \
  --rho 1050 --shifted-cq --reflections
```

[Aldahham 与 Banjai，式 (3.4)](https://arxiv.org/pdf/2203.00996#page=6)在声散射问题中利用了有限传播时延。这里将该生成函数用于每个弹性管段。记内部步长 $h$，$\delta=(1-\zeta)+(1-\zeta)^2/2$，$s=\delta/h$，管段长度 $\ell$，$m=\lfloor\ell/(ch)\rfloor$。标准传播因子是 $\exp(-\gamma\ell)$。修改后使用

$$
\zeta^m\exp[-(\gamma-s/c)\ell-s(\ell/c-mh)].
$$

- 在同一有阻尼的 FFT 轮廓上计算 $\zeta^m$，只需处理余下不足一步的无损传播和实际摩擦。纯时延恰为整数步时，任意已采样脉冲直接按样本平移。超出记录的传播项为零。初始条件仍为静息。
- 令 $C=A/(\rho c^2)$，$R(s)$ 为去掉惯性项后的轴向阻抗。[实现](../src/dispersive.cpp)用 $sC R(s)/(\gamma+s/c)$ 计算 $\gamma-s/c$，避免两个高频大数相减。支持固定速度剖面及 [Womersley](womersley.md) 摩擦。负载、结点和入口阻抗仍使用同一个 $s$。
- 含 Voigt 壁黏性的段在高频下 $\gamma$ 按 $\sqrt{s}$ 增长，不能提取正的波前时延。程序逐段检查实际壁时间常数，$\tau>0$ 时使用标准传播因子。允许同一棵树中存在两类管段。
- 整段传播用于求解网络。测点的前、后向波分别从两端按各自距离计算，移动测点不改变结点解。有限步长下，两个部分传播因子的乘积可能与整段略有不同。将长管拆成很多短段也会改变结果。对小于一步的传播时间没有改进。应做步长复核，不能根据单一算例推断任意反馈网络的稳定性或收敛阶。

[公共接口回归](../tests/install/consumer.cpp)分别检查整步和非整步的首个响应。`linearize_mean_wall` 原地更新传入树的截面积与波速。保留参考树时，从入口到中点为 10 个步长。加压后该时间变为 $9+\eta$ 步，$0<\eta<1$。此时无损、吸收端对照中第 9 步的流量应为 $Q_i(0)\exp(-3\eta/2)$，来自剩余传播因子在 $\zeta=0$ 处的常数项。它是离散卷积权重，不能将该样本时刻当作物理波前到达时间。

## 独立时域解

半径 1 cm，壁厚 1.5 mm，弹性模量 400 kPa，密度 1050 kg/m³。取 $A=\pi R^2$、$c=\sqrt{2Eh_w/(3\rho R)}=6.172134$ m/s、$Z_0=\rho c/A$。$Q_i=10^{-6}\exp[-10000(t-0.05)^2]$，负时刻为零。采用固定剖面指数 9，$\mu=0$ 或 0.004 Pa·s。读取 `peripheral.csv` 中 `conduit_p_pa` 和 `conduit_q_m3_s`，即动态阻抗吸收对照。黏性情形下单一常数电阻 $Z_0$ 不能保证全频吸收。

本项目从线性控制方程求完整波形。令 $a=x/c$，$b=11\pi\mu/(\rho A)$，$k=\sqrt{s(s+2b)}$。则 $\hat Q/\hat Q_i=e^{-ak}$，$\hat P/(Z_0\hat Q_i)=(s+2b)e^{-ak}/k$。定义

$$
G(t,a)={\bf 1}_{t\ge a}e^{-bt}I_0(b\sqrt{t^2-a^2}).
$$

由修正 Bessel 方程，$G_{aa}=G_{tt}+2bG_t$，且 $G(t,0)$ 的 Laplace 变换为 $1/k$。取衰减支得到 $\hat G=e^{-ak}/k$。因此 $Q=(-\partial_a G)*Q_i$，$P=Z_0[(\partial_t+2b)G]*Q_i$。两核均有 $e^{-ba}\delta(t-a)$ 项。令 $r=\sqrt{t^2-a^2}$，当 $t>a$ 时的连续部分分别为

$$
b e^{-bt}\frac{a}{r}I_1(br),\qquad
b e^{-bt}\left[I_0(br)+\frac{t}{r}I_1(br)\right].
$$

[参考代码](../tools/single_pulse.py)依 [DLMF 10.25.2](https://dlmf.nist.gov/10.25.E2) 展开到第 8 次幂，将各项化为截断高斯矩。仅在本算例 $bt\le0.713$ 范围使用。另用 SciPy 对原 Bessel 核直接积分，在[回归测试](../tools/validate_single_pulse.py)中保存七个独立取值。式 (15) 描述峰压衰减的渐近包络，完整时域核还包含拖尾。

### 9 m 测点，黏性组

不平移、滤波或去均值。相对误差为整条 1.7 s 记录的 $\|y-y_* \|_2/\|y_*\|_2$。峰时在各自最大样本附近用三点抛物线插值。采样步长与求解步长相同。

| 步长 (ms) | 标准压力误差 | 提取时延后压力误差 | 提取时延后流量误差 | 峰压时差 (ms)，标准 / 提取后 |
|---:|---:|---:|---:|---:|
| 2 | 82.13% | 0.07860% | 0.08298% | 15.381 / 0.01051 |
| 1 | 64.47% | 0.01991% | 0.02105% | 8.868 / 0.00302 |
| 0.5 | 34.51% | 0.00499% | 0.00528% | 4.380 / 0.00078 |
| 0.25 | 11.21% | 0.00125% | 0.00132% | 1.620 / 0.00020 |

[全部 96 个指标](../validation/single-pulse.csv)还包含无黏性及 1 m、5 m 测点。减小步长时剩余时延占单步的比例也会变化。

## 六种公开数值解

[Figshare v1，CC0](https://doi.org/10.6084/m9.figshare.1586944.v1) 的 [Benchmark1_SinglePulseModel.zip](https://ndownloader.figshare.com/files/2386679) 包含六种方法、两种黏度、八个时刻，共 403248 个压力值。[重评分脚本](../tools/reference_single_pulse.py)将 kPa 转成 Pa，保留各自网格和重复的间断单元端点。在相邻样本之间对误差平方与参照平方分别作梯形积分。论文图中的包络在各自采样峰位置计算，取 $P_{\mathrm{peak,inv}}=10^{-6} Z_0$。

[全部 96 组空间对照](../validation/single-archive.csv)中，黏性采样峰相对式 (15) 的偏差绝对值小于 0.615%。窄脉冲即使峰值接近，波形也可能因数毫米的相位差而产生数个百分点的误差。

无黏性组另用[平方根管壁特征关系](nonlinear.md)。纯前向波满足 $c_{\rm loc}=c+U/4$、$A_{\rm loc}=A(1+U/(4c))^4$、$P=\rho U(c+U/8)$。用出发时间 $w=t-x/(c+5U/4)$ 求解 $A_{\rm loc}U=Q_i(w)$。在给定振幅和管长下，脉冲的光滑部分不会形成激波。由 $1.25 x\max |Q_i'|/(A c^2)<0.09$ 可直接检查。该对照只用于无黏性无反射的单波。

在 1.5 s，DCG、FEM、FVM、McC、STM 与线性解的相对差异为 5.01%–6.44%，改用非线性特征线解后为 0.28%–0.92%。LCG 的差异从 4.49% 增至 7.12%。这些数字同时受输出时钟、空间离散和模型选择影响，不能仅凭这一项给方法排序。

## 55 段树的转移检验

采用 [Alastruey 等（2009）的几何与 28 个 RCR](periodic.md)，固定第 27 段中点。两组对照使用不同的输入。

- [40 ms 短脉冲](../validation/shifted-pulse.csv)沿用[归档原生对照](rcr-tracking.md)，无黏性，采样 4 kHz。单步时外周压力与独立特征线程序的相对差从 0.0614% 降至 0.00213%，与原生有限体积解的差从 0.2054% 降至 0.1911%。更小的时域离散差不保证对另一种模型的差异等比例下降。
- [1–20 Hz 正弦叠加](../validation/shifted-harmonic.csv)每频点 1 mL/s，零均值。壁为弹性，$\mu=0.004$ Pa·s。比较第 18 拍与 `eon-periodic` 频域解。在 1 kHz 下，固定剖面的压力和流量误差分别从 1.402%、1.024% 降至 0.0574%、0.0389%。Womersley 下分别从 1.281%、0.958% 降至 0.0669%、0.0454%。表中另列第 17 与 18 拍的差异和 11–20 Hz 复谐波误差。

## 复算

在项目根目录执行。前两项只用 Python 标准库和已构建程序，公开数值解的重评另需原始压缩包，制图需 NumPy、Matplotlib 和中文字体。图中读取随项目保存的公开解评分表。

```sh
python3 tools/validate_single_pulse.py build/eon-track --out results/pulse
python3 tools/validate_shifted_cq.py build/eon-track build/eon-periodic results/shifted-tree
python3 tools/reference_single_pulse.py /path/to/Benchmark1_SinglePulseModel.zip results/archived.csv
python3 tools/plot_single_pulse.py results/pulse results/pulse.svg
```

压缩包 SHA-256 为 `da31f4730aa3236e6dd3a686cc92a9bc19887807122b7b31f73c0ae695a2f86e`。数值结果用于算法核对，未使用患者数据。
