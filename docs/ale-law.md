# 整拍压差与做功能否由同一个孔口定律解释

[整拍图模型](graph-cycle.md)使用三项压降关系。类似的黏性、惯性和二次项也见于 [Young 与 Tsai 的非定常狭窄流实验](https://www.sciencedirect.com/science/article/pii/0021929073900122)和[降阶模型比较](https://pmc.ncbi.nlm.nih.gov/articles/PMC6379830/)。狭窄管段与横向破口的几何不同。这里仅检验这一组函数能解释多少合成数据，不移植实验系数。

## 命令与输出

```sh
build/eon-wave --opening-ledger examples/ale/extra-steps.csv law-output \
  --period .8 --cuts examples/ale/extra-cuts.csv --fit-law --compare-families
```

[库函数](../include/eonwave/opening_law.hpp) `fit_opening_law(dt, dp, q)` 接受等长的步长、步末压差和流量数组，单位分别为 s、Pa、m³/s。命令使用开口切面的均压差，对真腔侧 `entry`、假腔侧 `exit` 和两者平均 `midpoint` 分别计算。缺自由切面速度节点的两例不拟合。所有诊断均独立于[原始判向](ale.md)。

- `opening_law.csv` 每个输入流量定义一行。`rank` 表示缩放后三列设计矩阵的数值秩。`r_pa_s_m3,l_pa_s2_m3,k_pa_s2_m6` 为三项系数。`observed_work_w` 是观测均压差乘该行选用的流量再取时间平均，未加面内压力修正。
- `opening_law_steps.csv` 列出观测、回代压差及观测减回代的差。拟合使用整拍的同一组数据，不能把残差当作对新工况的预测误差。
- `minimum_mean_pa,maximum_mean_pa` 给出严格匹配观测做功时可能的平均压差区间。负观测功时区间留空。`moment_bound_pa` 是放开严格做功约束后仍成立的波形 RMS 误差下界。

## 先做不依赖拟合参数的检查

设 $p$ 是均压差，$q$ 是所选流量。尖括号表示按步长加权的一拍平均。检验的是周期回绕的后向欧拉关系

$$
y_j=Rq_j+L(q_j-q_{j-1})/\Delta t_j+Kq_j|q_j|,\qquad R,L,K\ge0.
$$

无自由截距。对不等步长也有

$$
\langle yq\rangle=R\langle q^2\rangle+
\frac{L}{2T}\sum_j(q_j-q_{j-1})^2+K\langle|q|^3\rangle.
$$

中项为后向差分的离散功。把它设为零会改变可行性检验。对非零、非恒定的流量，每项的平均压降与该项功率之比分别为

$$
s_R=\frac{\langle q\rangle}{\langle q^2\rangle},\quad
s_L=0,\quad
s_K=\frac{\langle q|q|\rangle}{\langle |q|^3\rangle}.
$$

将最小和最大比值记为 $s_-,s_+$。若要求观测功 $W=\langle pq\rangle\ge0$ 恰好匹配，平均压降只能在 $[s_-W,s_+W]$ 内。原理是用三项非负功率加权平均。若 $q$ 为非零常数，惯性列恒为零，应移除 $s_L$。若 $q$ 恒为零，模型只给出零压降。

进一步设 $d=\langle p\rangle$，$\|z\|=\sqrt{\langle z^2\rangle}$。对任一可行波形，Cauchy–Schwarz 不等式给出

$$
\|p-y\|\ \ge\
\max\left(0,\ \frac{-W}{\|q\|},\
\frac{s_-W-d}{\|1-s_-q\|},\
\frac{d-s_+W}{\|1-s_+q\|}\right).
$$

零法向量对应的冗余不等式跳过。实现对舍入量级的违反量留有余量。这个下界不要求最优拟合恰好匹配原始功率。落入均压可行区间也不能保证重现波形。

## 再用全波形寻找最佳系数

[实现](../src/opening_law.cpp)按 $\sqrt{\Delta t_j/T}$ 加权并分别归一化三列，最小化 $\|p-y\|$。枚举 8 个非负最小二乘候选子集，用两遍修正 Gram–Schmidt 正交化，独立方向的归一化余量阈值为 $10^{-10}$。只保留非负解。系数为正的列须与残差正交，其余列与观测减拟合的内积不得为正。`optimality_error` 记录缩放后的最大违反量，超过 $5\times10^{-9}$ 报错。数值秩小于 3 时只给拟合波形及统计量，三个系数留空。满秩本身不能保证抗噪性。

[测试](../tests/opening_law.cpp)含已知正逆流、量纲缩放、缺秩、负功、非等步长和 500 组随机最优性检查。[独立复算](../tools/validate_ale_law.py)直接重建压力和惯性离散功，可额外与 [SciPy 非负最小二乘](https://docs.scipy.org/doc/scipy/reference/generated/scipy.optimize.nnls.html)比较。

## 一个对流量选取敏感的反例

侧支接真腔，远端开口，厚度方向 1 层，步长 40 ms。观测平均压差 −6.035 mPa。下表的可行区间要求严格匹配对应流量的均匀压力功。最后两列来自不要求严格匹配功率的非负最小二乘。

| 选取流量 | 观测功，nW | 匹配功时的均压区间，mPa | 误差下界，mPa | 最优均压，mPa | 最低波形 RMS 误差，mPa |
|---|---:|---:|---:|---:|---:|
| 真腔侧 | 4.096 | 0 至 14.902 | 6.035 | +3.572 | 12.936 |
| 两侧平均 | 4.058 | −1.606 至 13.119 | 4.412 | +2.427 | 11.405 |
| 假腔侧 | 4.021 | −3.772 至 11.379 | 2.243 | +1.433 | 10.071 |

为了避免只抽三个流量，令 $q_\lambda=(1-\lambda)q_x+\lambda q_e$，$\lambda\in[0,1]$ 在整拍固定。这个定义对应选用介于两侧均压间的压力基准 $p_g=(1-\lambda)\bar p_e+\lambda\bar p_x$ 计算均匀压力功。它不改变两份原始输送。六组网格的两侧均值为正，观测功为正，$d<0$，任意这样的混合均有正负样本。因此匹配两项统计量的充要条件简化为

$$
F(\lambda)=\langle p q_\lambda\rangle\langle q_\lambda|q_\lambda|\rangle
              -d\langle |q_\lambda|^3\rangle\le0.
$$

按每个时刻的 $q_\lambda=0$ 分段后，$F$ 至多三次。在每个 $[a,b]$ 上，导数的三个 Bernstein 系数为 $F'(a)$、$3(F(b)-F(a))/(b-a)-F'(a)-F'(b)$、$F'(b)$。本组数据的每一段三个系数都严格为正。[脚本](../tools/validate_ale_weights.py)对已存十进制数使用有理数运算，验证严格递增后以 $10^{-10}$ 宽度夹住临界权重。表中区间只针对这些离散数据，不代表实测精度。

| 厚度方向层数 | 40 ms | 20 ms | 10 ms |
|---|---:|---:|---:|
| 1 | 无可行权重 | 无可行权重 | 无可行权重 |
| 2 | $0\le\lambda\lesssim0.662033$ | $0\le\lambda\lesssim0.565231$ | $0\le\lambda\lesssim0.448386$ |

[精确符号检查与根区间](../validation/ale-weights.csv)说明厚度方向 2 层时，取两侧平均流量在 40 和 20 ms 通过两项检查，在 10 ms 不能通过。上述结论限于常系数、零截距、给定相位及 BE 时间差分。更换离散、允许压差零点偏移、引入历史项或考虑面内压力分布后都需另行检验。

## 压差零点最少要改动多少

给压差加常数 $\delta$，保持观测流量不变。这样均压变为 $d+\delta$，做功也变为 $W+\delta\langle q\rangle$。对给定混合流量，令

$$
C=\langle |q|^3\rangle-\langle q\rangle\langle q|q|\rangle .
$$

这是 $q$ 与严格递增函数 $q|q|$ 的协方差，流量非常数时 $C>0$。当 $0\le\delta<-d$ 时，原可行性检查变为 $F(\lambda)-\delta C\le 0$。在 $\delta=-d$ 时，单用惯性列即可给出零均压与正功。因此给定 $\lambda$ 所需最小上移量为

$$
\delta_*(\lambda)=\max\{0,\min[-d,F(\lambda)/C]\}.
$$

对本组输入，[有理数检查](../tools/validate_ale_weights.py)还验证了 $F-\delta_*(0)C$ 在每个分段上递增。若原问题无解，它在 $\lambda=0$ 非负。任意更小的偏移使该式对每个 $\lambda$ 都严格为正。因此这一组的全局最小偏移可在假腔侧取得。这个推断依赖本组数据的符号及单调性，未假设对其他工况也成立。

| `side_true` 远端 | 允许任选固定权重，mPa | 固定两侧平均，mPa | 固定真腔侧，mPa |
|---|---:|---:|---:|
| 1 层，40 ms | 2.246 | 4.413 | 6.035 |
| 1 层，20 ms | 3.574 | 5.010 | 5.010 |
| 1 层，10 ms | 2.268 | 2.268 | 2.268 |
| 2 层，40 ms | 0 | 0 | 0.990 |
| 2 层，20 ms | 0 | 0 | 1.018 |
| 2 层，10 ms | 0 | 0.100 | 1.091 |
| [局部一级](ale-refinement.md)，40 ms | 2.844 | 5.186 | 6.556 |
| 局部二级，40 ms | 1.553 | 3.275 | 5.173 |

两级局部加密都没有找到能同时匹配原均压与做功的固定权重。表中数值是改变**两面压差**的敏感性试验。对两面加相同的绝对压力常数不会改变压差。这些偏移没有写回原波形，也不估计传感器精度。

## 同一系数能否用于其他工况

[留出表](../validation/ale-law-transfer.csv)只在原型的两个开口、三种流量定义上分别估计系数，再把每组系数直接用于其他工况中位置和面积相同的开口。排除被缩小的孔和封闭孔，共 11 个留出开口。以两侧平均流量计算，逐开口波形 RMS 的均值由各自拟合时的 0.01288 Pa 变为沿用原型系数时的 0.10223 Pa。仍使用三维流量作为输入，因此这是**局部压降关系**的跨工况检验。规定入口和负载后独立预测流量的结果见[全图检验](ale-graph.md)。
