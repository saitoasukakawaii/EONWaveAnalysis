# 有环网络的整拍交换与孔口压降

[图网络和输入格式](harmonic-graph.md) · [双腔定位与留出验证](paired.md) · [导管压力实测](tbadflow.md)

## 一次运行

下面的[合成网络](../examples/graph)有近端和远端两个开口。中间的膜片可以移动，流体不能穿过它。相同的输入可先去掉最后一行选项，得到线性对照。每次使用新的输出目录。

```sh
d=examples/graph
build/eon-graph "$d/segments.csv" "$d/loads.csv" "$d/sources.csv" results/orifice \
  --links "$d/links.csv" --mu .0035 --profile womersley \
  --period 1 --samples 512 --net-atol 1e-9 --net-rtol .01 \
  --orifices "$d/orifices.csv" --harmonics 15
```

`--period T --samples N` 要求显式给定直流行，包括零均值的激励。默认连续时间模型要求频率为 $h/T$，$0\le h<N/2$，同一频率可以在多个节点注入。正频率采用双边归一化系数和 $\exp(+i\omega t)$。例如余弦振幅 10 µL/s 的实系数为 $5\times10^{-9}$ m³/s。半开时刻 $t_j=jT/N$，可用非二次幂点数。连续线性问题只求所列频率，省略者视为零。

| 输出 | 物理意义 |
|---|---|
| `node_cycle.csv` | 节点压力相对公共出口基准，输入流量向内为正，终端流量向外为正 |
| `segment_cycle.csv` | 管段起点和终点的流量，两个截面同向取正 |
| `link_cycle.csv` | 起点减终点压差、流体交换、膜片位移率和位移体积。位移为正表示起始腔相对等压状态增加体积 |
| `volumes.csv` | 每个源、负载、管段端口和开口的正向、反向、净体积及数值界限。单位 m³ |
| `orifices.csv` | 启用二次项时，报告平均二次项耗散功率、迭代次数、求积点数、回代残差和截断误差指标 |
| `orifice_drop.csv` | 二次项的复数压降系数，单位 Pa |
| `step_power.csv` | 仅逐步模式输出，给出各频率权重及链接和末端的时间离散耗散，单位 W |

## 体积与符号

$V_+=\int_0^T\max(q,0)\,dt$，$V_-=\int_0^T\max(-q,0)\,dt$。两者均为非负数。这个方向约定与[相位对比流量的正向、反向和净量定义](https://pmc.ncbi.nlm.nih.gov/articles/PMC10317921/)一致。净量直接用 $V_{\rm net}=T\hat q_0$，避免大数相减。`exchange` 仅包含流过开口的液体，不含膜片位移率 $C\,d\Delta p/dt$。纯膜片的交换方向标作 `closed`。

程序在相邻采样间线性插值，包括最后一点回到第一个点的区间，遇零点按两侧三角形分别积分。若 $2\sum_{h>0}|\hat q_h|\le |\hat q_0|$，波形不变号，直接按直流量分配正反向体积。一般情况下，正部函数的 Lipschitz 常数为 1，线性插值误差的积分不超过 $T(T/N)^2\max|q''|/12$。所以对任一方向体积，保留频带内的绝对误差界为

$$
B=\frac T6\sum_{h>0}|\hat q_h|\left(\frac{2\pi h}{N}\right)^2 .
$$

`split_bound_m3` 给出 $B$。它没有计入测量误差、几何偏差、原始频带以外的波形或求解误差。若绝对净量不超过

$$
{\tt atol}+{\tt rtol}(V_++V_-+2B)+G,
$$

则方向记为 `unresolved`。`--net-atol` 单位 m³，`--net-rtol` 取 0 到 1，默认为零。$G$ 是周期乘以直流节点最大失衡及 64 倍机器精度乘源流量振幅和的总和。它只用于抑制舍入误判。其余情况按边方向输出 `forward` 或 `reverse`。闭合假腔净交换应为零，入口与远端单独的净量可以很大且方向相反。

## 非线性孔口

`--orifices` 的三列为 `id,area_m2,cd`。仅允许指定已存在且 $R>0$ 的液压链接，面积 $A_o>0$，$0<C_d\le1$。模型采用[有效孔口面积的 Bernoulli 关系，式 3.29](https://ruizbaier.github.io/myPapers/qlrr_cmame17.pdf#page=19)，把有效面积固定为 $C_d A_o$。保留线性黏性项和惯性项，允许双向流动。

$$
\Delta p=Rq+L\dot q+K|q|q,\qquad
K=\rho/(2(C_d A_o)^2).
$$

动压损失只作用于液压支路，平行膜片感受完整的 $\Delta p$。模型没有阀门开闭规律，也不包含射流冲击、组织接触或局部三维涡耗散。示例中的面积和系数是测试设定。

采用[谐波平衡法](https://www.sam.math.ethz.ch/sam_reports/reports_final/reports2019/2019-55.pdf)处理周期非线性。指定 `--harmonics H` 时显式求解 0 至 H 阶，包括未受驱动的谐波。最多保留 511 个正频率，$H<N/2$，且 H 不得小于输入最高阶。$m$ 个孔口有 $m(2H+1)$ 个实未知量，上限 1024。原图单频的未知量上限也为 1024。

1. 每个频率在同一个线性系统中求原激励和各孔口单位串联压降的响应。记交换流量基解为 $a$，响应矩阵为 $Y$。
2. 仅对孔口交换流量求解 $x-a-Y\Pi_H(K|x|x)=0$。$\Pi_H$ 表示投影到保留频带。导数来自 $2K|x|$ 的频域卷积并包含负频率共轭项。用阻尼 Newton 迭代，要求加权残差不超过基解范数的 $5\times10^{-12}$。零基解直接返回。
3. 将所得压降带回完整图，重新解出压力、流量、功率并核对孔口流量。周期平均功率包含 $R\langle q^2\rangle+K\langle |q|^3\rangle$。非线性项可在不同谐波间传递能量，判断耗散需合计所有频率。

非线性求积使用不小于 $\max(256,32(H+1))$ 的最小二次幂点数，独立于输出采样点数。`projected_error_pa` 为回代后保留频带内的二次压降 RMS 差，`omitted_rms_pa` 为同一求积网格上未保留的二次压降 RMS。后者是截断诊断，不能直接作为波形误差上界。增加 N 只改善输出插值。要检验模型截断误差，还要增加 H。

## 与逐步时间积分比较

使用 `--time-symbol be` 或 `--time-symbol bdf2` 可以重现固定步长、已达周期稳态的后向欧拉和二阶后向差分方程。线性和带孔口的网络均可使用。下面用 20 步求解示例，可单独去掉 `--orifices` 一行。

```sh
d=examples/graph
build/eon-graph "$d/segments.csv" "$d/loads.csv" "$d/sources.csv" results/be \
  --links "$d/links.csv" --mu .0035 --profile womersley \
  --period 1 --samples 20 --time-symbol be \
  --orifices "$d/orifices.csv"
```

设 $\Delta t=T/N$，$z=\exp(-2\pi i h/N)$。依照 [Lubich 的卷积求积方法](https://people.math.ethz.ch/~hiptmair/Seminars/CONVQUAD/Articles/LUB04.pdf)，把时间导数替换为相应的差分符号，再在该复频率上计算管段、壁面记忆、膜片、开口和末端的响应。

$$
s_{\rm BE}=\frac{1-z}{\Delta t}, \qquad
s_{\rm BDF2}=\frac{3-4z+z^2}{2\Delta t}.
$$

输入为 $N$ 个离散值的归一化 DFT，未列阶次补零。保留 $0\le h\le\lfloor N/2\rfloor$，偶数步时 $h=N/2$ 仅有一个实系数，和直流一样权重为 1，其余为 2。不要把连续 Fourier 系数直接截断来代替同一步长的输入采样。CLI 要求 $3\le N\le1024$。此模式无需 `--harmonics`，有 $m$ 个孔口时要求 $mN\le1024$。二次项直接在相同的 N 个时刻计算，包括离散混叠。`omitted_rms_pa` 必为零，只说明离散频率齐全。

正反体积分别使用 $\Delta t\sum_j\max(\pm q_j,0)$。网格含 $t=0$，它也代表周期末端。`split_bound_m3` 为零只表示该有限和没有插值项。时间离散误差需要用不同步数另行检查。`link_step_w` 给出 $w\operatorname{Re}(s)\sum_l(L_l|\hat q_l|^2+C_l|\widehat{\Delta p_l}|^2)$，`terminal_step_w` 给出 $w\operatorname{Re}(s)\sum_k C_k|\hat p_{{\rm cap},k}|^2$。两项均已计入 `balance.csv`，不重复相加。管段两端的功率差仍包含时间离散的贡献。这一比较仅统一时间算子，未引入三维的空间离散、初态、对流及组织运动。

## 独立检查

- [积分测试](../tests/harmonic_cycle.cpp)用带直流偏置的余弦解析积分检查 15 至 2048 点、变号、触零和单向流。
- [孔口测试](../tests/orifice.cpp)用串并联电阻的解析根、纯余弦的解析系数、带储容的反向并联双孔口制造解及多种数值缩放检查正负号、功率和谐波。混合双向流的 RMS 误差除以激励基波振幅，3、15、31、63、127 阶依次约为 1.560%、0.0577%、0.0114%、0.00205%、0.000360%。
- [命令行检查](../tests/graph_cli.py)从时域 CSV 独立计算压降的离散 Fourier 系数、功率和流量平衡。[双腔频带扫描](../validation/paired-band.csv)比较 7、15、31、63 阶与原生时域观测。
- C++ API 提供 [`HarmonicCycle`](../include/eonwave/harmonic_cycle.hpp) 和 [`solve_graph_cycle`](../include/eonwave/graph.hpp)。前者接受稀疏频率表，后者接收从直流到 H 阶、按节点顺序排好的全频带输入。
- [逐步制造解](../tests/graph_steps.py)独立按周期索引差分，检查 19、20、32 步的线性与非线性网络，包括非零 Nyquist、末端电容压力和各项平均功率。带 Womersley 摩擦的变径示例在 64、128、256 步时，入口 1 Hz 复压力相对连续解的误差依次为 4.570%、2.299%、1.153%（BE）和 0.3018%、0.07566%、0.01893%（BDF2）。C++ 调用使用 `GraphTimeGrid` 和 `CycleSampling::step_values`。
