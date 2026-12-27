# 弹性与黏弹性管树的三阶频域修正

`eon-periodic --third-order` 一次写出线性、二阶和三阶解。默认求解仍为线性。适用范围与[二阶修正](second-order.md)相同，要求单入口流量、弹性或 Voigt 平方根管壁、固定速度剖面，末端使用纯电阻或 RCR。先核对压力工作点，保留全部末端参数，再比较各阶结果。

**三阶的价值取决于入口频带和测点。** [九段模型](jcj9.md)上压力、流量和面积误差都下降。公开 ADAN56 算例保留 64 阶时，对 FVM 的 12 处平均流量误差反而从 1.79% 升至 2.28%。保留更多高频后差距进一步扩大。

![三阶减二阶的误差、不同参照下的流量比较及入口带宽](../validation/cubic.svg)

## 使用

以下命令以[九段动脉的归档工况](jcj9.md)生成输入，再指定 32 阶入口、96 阶响应。目录需事先不存在。`--drive-bins` 对整拍周期序列作 Fourier 投影，保留直流和前 $K$ 次谐波，要求 $0\le K\le H$。`--bins` 指定输出上限 $H$，必须低于 Nyquist 频率。省略入口选项时沿用原始输入。投影可能改变起始流量，启动模拟仍要求零初始流量。若原始首值为零，投影后首值的绝对值小于等于 $128\epsilon_{\rm mach}\max|Q|$，启动模拟将其置零以消除 FFT 舍入差。

```sh
python3 tools/validate_jcj9.py build/eon-periodic results/jcj9
d=results/jcj9/33
build/eon-periodic "$d/segments.csv" "$d/loads.csv" results/jcj9/inflow.csv results/band32 \
  --sites "$d/sites.csv" --rho 1060 --mu .004 --profile 9 --mean-wall 7332.71 \
  --resistance explicit --third-order --area --ends --drive-bins 32 --bins 96
```

- `drive.csv` 仅在指定 `--drive-bins` 时生成，列出原始、投影和移除的流量。各对照组共用同一投影。它不提供失去的测量带宽，也不作因果滤波。
- `third_order.csv`、`third_order_harmonics.csv` 和可选的 `third_order_ends.csv` 沿用[二阶表的列、位置和单位](second-order.md#读结果)。静压、总压、流量和面积分别截到三阶。对截断后的静压和流量直接使用完整非线性本构或动压公式，会混入更高阶。
- `third_order_scale.csv` 列出各管段中点三阶与二阶的增量 RMS，压力单位 Pa，流量单位 m³/s。`report.md` 统计三阶非零且不小于二阶的管段数，跳过虚拟根。结合绝对量判断，二阶接近零时，增量比值可能很大。这些量不提供截断误差上界。
- C++ 接口 [`solve_third_order`](../include/eonwave/third_order.hpp) 返回 `ThirdOrderSolution`。`second.linear`、`second.bins` 和 `bins` 依次为三个累计解。合成函数沿用 `signals`、`midpoint_area` 和 `endpoints`。所有公开谱只含 $0$ 到 $H$。本次内部二阶求积可能比单独运行 `--second-order` 更密。

## 方程

沿用 [Boileau 等（2015）](https://doi.org/10.1002/cnm.2732) 的固定剖面速度方程及 [Sazonov 与 Nithiarasu（2019）第 6 节](https://doi.org/10.1007/s10237-019-01146-0) 的逐级摄动思路。下述三阶源项是本项目对[二阶总压形式](second-order.md#方程与求解)的推导。先写弹性情况。令 $A,c$ 对应线性平均中点压力 $P_*$，$D=\rho c^2$，$d_1=(P_1-P_*)/D$，$d_2=p_2/D$。$P_1,Q_1$ 是线性量，$p_j,q_j$ 对 $j\ge2$ 仅指各阶增量。令 $s=i2\pi h/T$，$L_f=\rho/A$，$R=2\pi(\zeta+2)\mu/A^2$。

对 $U=(Q/A)(1+d/2)^{-2}$ 及摩擦项 $RQ(1+d/2)^{-4}$ 展开。三阶动压 $K_3=\rho Q_1(q_2-Q_1d_1)/A^2$，附加总压 $H_3=p_3+K_3$。逐频求解

$$
\begin{aligned}
\partial_x H_3+(s L_f+R)q_3 &=
(s L_f+2R)[Q_1d_2+q_2d_1]_h
-\left(\tfrac34 s L_f+\tfrac52 R\right)[Q_1d_1^2]_h,\\
\partial_x q_3+s(A/D)H_3 &= s(A/D)[K_3-Dd_1d_2/2]_h .
\end{aligned}
$$

面积增量为 $A(p_3/D+d_1d_2/2)$。入口 $q_3=0$。分叉共享 $H_3$，流量增量守恒。末端用静压 $H_3-[K_3]_h=Z_{\rm load}q_3$。没有在增量上再次施加流出压。

指定 `--wall-time` 或 `--walls` 后，按[黏弹性管壁方程](voigt37.md#管壁方程)逐频计算半径响应。构成乘积前要先从静压中分离弹性分量，动压和末端阻抗条件保持原定义。

[全树消元](../src/second_order.cpp)沿用二阶传播算子。[管内重建](../src/third_order.cpp)保留二阶两端入射特征量，用六个 Gauss 节点上的带积分因子源项，分别从左右边界向内累积。积分因子局限在 $|\gamma|\Delta x\le1$ 的小区间内。对每个 Gauss 节点积分 Lagrange 基函数，求得当地 $H_2,q_2$，再计算三阶源。

入口最高为 $H$ 时，二阶可达 $2H$，其中一部分与负频率相乘会重新进入 $[-H,H]$。程序为内部二阶解扩展传播参数，一阶带外系数为零。乘积网格点数严格大于 $4H$，防止 $3H$ 带宽的三次乘积混叠到保留频带。给定更低的入口上限 $K$ 时，输出至 $3K$ 即包含该三阶多项式全部频率，前提是采样率足够。

## 独立核对与适用边界

1. [解析测试](../tests/third_order.cpp)对恒流下的平方根管壁精确积分，再将逆关系展开，覆盖零流、正流、逆流。另检查倍增入口后三阶增量放大八倍、静脉压力平移、分叉守恒、末端阻抗。第 8 谐波驱动分别用 17 点和 101 点计算，检验第 16 次与负频率混频回到第 8 次的贡献。
2. [空间射击法](../tools/audit_cubic.py)使用静压与速度作未知量，对两侧完整 Fourier 系数直接卷积。由 SciPy DOP853 对空间常微分方程逐阶积分，以端点残差反推入口压力。纯电阻、RCR，两种流体黏度、三种管壁时间常数及两档输出上限共 [24 例](../validation/cubic-shooting.csv)，入口、中点、出口静压和流量等的最大无量纲绝对差低于 $9.4\times10^{-15}$。压力、流量、面积的尺度分别为 $\rho c^2,Ac,A$。这是对同一截断方程的数值核对。
3. [直管和分叉](elastic.md)沿用原始压力时钟、数据和归一化方法。[17 项指标](../validation/cubic-elastic.csv)中，三阶对 FVM 有 5 项改善，对三维解有 10 项改善。胸主动脉压降在平均压力线性解、二阶、三阶下，对 FVM 的误差依次为 5.66%、1.17%、0.50%，对三维解则为 5.32%、7.03%、6.38%。
4. [ADAN56 六种方法、12 处逐点比较](../validation/cubic-adan56.csv)使用每段 27 片、64 阶。与二阶相比，三阶的平均流量误差对五种方法增加，对 STM 从 4.44% 降到 4.11%。[网格及频带](../validation/cubic-grid.csv)中改为 81 片后，对 FVM 的三阶流量误差变化不到 0.0001 个百分点。固定 27 片，把谐波上限从 32 提高到 499，误差从 1.45% 增至 6.67%。2,079 段中三阶流量增量 RMS 不小于非零二阶增量的段数从 12 增至 1,666。

### 区分入口与输出频带

[控制试验](../validation/cubic-bandwidth.csv)每段 9 片，全部与同一份公开 FVM 比较。`drive_change_pct` 为入口对 1000 个原始分段线性取样的相对 L² 百分数，`*_vs_previous_pct` 为各站波形对同组上一档输出的相对 L² 百分数的平均值。下列两个问题需分别判断。

- 固定截到 $K=16,32,64,128$ 的入口，分别将输出扩展至 $K,2K,3K,\min(4K,499)$。三阶流量在最后两档间的平均变化均小于 $4\times10^{-11}$%。入口固定后，输出超过三倍频带没有带来新的可分辨波动。
- [22 点入口](../examples/adan56/drive.csv)有斜率跳跃，对应分段线性函数的高次系数含 $1/h^2$ 因子。传播方程中的时间导数会放大高频来源的修正。将入口 Fourier 系数乘以 $\exp[-(2\pi h\sigma/T)^2/2]$，取 $\sigma=5$ ms 和 10 ms 作为平滑对照。499 阶时入口改变 0.91%、2.54%，三阶流量误差为 1.48%、1.43%。此处改变了边界条件，不能据此宣称同一输入下的精度提高。

先查看入口采样、形状和异常的高阶增量，改变 $K$ 与 $H$ 各做一次敏感性试验。需要保留陡峭波前或高阶修正不再减小时，应对照非线性时域计算。三阶展开不含激波捕捉、局部三维损失或 Womersley 流体摩擦。参见[37 段管网的 Voigt 壁实测对照](voigt37.md)。

## 复算

数值基准使用项目中已有的 [Boileau 等的公开数据](https://doi.org/10.6084/m9.figshare.1586944.v1)。入口、时钟和单位见[直管与分叉](elastic.md)及 [ADAN56](adan56.md)。完整频带扫描会使用较多内存，日常回归可运行 `ctest --test-dir build -R 'cubic|third_order|periodic_drive|periodic_jcj9' --output-on-failure`。

```sh
python3 tools/validate_cubic.py build/eon-periodic results/cubic
python3 tools/validate_bandwidth.py build/eon-periodic results/cubic-band
python3 tools/audit_cubic.py build/eon-periodic results/cubic-shot
python3 tools/plot_cubic.py validation results/cubic/figure.svg
```

前两条只依赖 Python 标准库。独立射击法另需 NumPy、SciPy，绘图需 NumPy、Matplotlib 与中文字体。
