# 非线性管树的周期谐波平衡

`eon-periodic --harmonic-balance` 给出单入口流量驱动下的周期解。适用于平滑亚临界流、逐段均匀的弹性或 Kelvin–Voigt 平方根管壁、固定速度剖面及静压电阻或 RCR 末端。默认仍求[线性解](periodic.md)。可同时指定 [`--third-order`](third-order.md) 比较线性、二阶、三阶和谐波平衡四组结果。

**先看带宽，再看迭代残差。** 在一个双频直管算例中，只留四阶时，复核残差已低至 $8.23\times10^{-14}$，整拍流量误差仍有 5.50%。保留 48 阶后，流量差降至 0.00331%，此时还需检查时域参照的离散误差。[独立复算、网格对照与八处实测](balance-validation.md)给出数值和复算命令。

## 先跑一个示例

在项目根目录[构建命令行程序](../README.md)后运行。下面为 [55 段算例](periodic.md)的黏性扩展，入口是按文献图形重建的近似。请使用新输出目录。

```sh
d=examples/alastruey2009
python3 "$d/inflow.py" > build/q55.csv
printf 'id\n1\n15\n' > build/sites55.csv
build/eon-periodic "$d/arteries.csv" "$d/loads.csv" build/q55.csv results/balance55 \
  --rho 1050 --mu .004 --profile 9 --resistance total --bins 32 --drive-bins 20 \
  --harmonic-balance --balance-shift .09 --balance-iterations 240 --balance-tail \
  --area --ends --sites build/sites55.csv
```

本地一次计算用 30 次迭代，最终在 512 个乘积采样点上复核，残差约 $2.51\times10^{-10}$。迭代次数随平台的浮点舍入略有变化。`--sites` 只选波形和频谱输出，计算仍覆盖所有 55 段和 28 个出口。输入和输出均用 SI，沿下游为正。

| 文件 | 如何阅读 |
|---|---|
| `balance.csv` | 与 `full.csv` 同一时间轴，含虚拟根和所选管段的中点静压与流量。`--area` 加入面积 |
| `balance_harmonics.csv` | [同二阶表](second-order.md#读结果)的复系数。保留非负频率，以正指数合成，正频率按双边谱归一。管段两端分别列静压和总压 |
| `balance_ends.csv` | 指定 `--ends` 时给出所选管段近端、远端波形，流向约定两端相同 |
| `balance_trace.csv` | `iterate` 记录当步输入状态，`doubled_residual` 只在试验输出时填写。最后的 `verify` 行在加密网格上检查返回状态 |
| `balance_budget.csv` | 全树每个正长度管段一行，给出周期平均功率、积分方程差和相位区间界 |
| `balance_ports.csv` | 入口和全部末端的静压功率、动能通量、电阻耗散、平均储能及边界残差，独立于 `--sites` |
| `balance_tail.csv` | 可选的全树中点带外试算，列出带内 AC 的 RMS、带外试算 RMS 及其峰值阶数。带外为零时阶数留空 |
| `balance_tail_harmonics.csv` | `--balance-tail` 另给出所选站点的带外试算系数，列和单位与 `balance_harmonics.csv` 相同 |
| `observation_*.csv` | [提供实测文件时](observations.md)增加 `balance` 模型。时钟比较中两个模型使用同一位移 |
| `report.md` | 模型、迭代设置、估计工作内存和复核结果。匹配对照、逐频传播量、启动回放和简化参数仍取自线性模型 |

`balance.csv` 中的面积和端口总压已投影回保留频带。用导出的有限频带波形逐点平方或相除，会重新生成带外分量。判断半径和速度时应使用下述管内状态及区间界。

## 选择参数

入口只保留至 $K$ 次（`--drive-bins`），响应保留至 $H$ 次（`--bins`），$0\le K\le H<N/2$，$N$ 是原始每拍样本数。省略入口截断参数时，直接从原始序列提取至 $H$ 次。新生成的频率可高于 $K$。可先固定 $K$ 增大 $H$，再固定 $H$ 改变 $K$。几何渐变需单独增加分片数。

| 选项 | 默认 | 用途 |
|---|---:|---|
| `--balance-tol` | 1e-9 | 原映射归一化残差阈值，须在 0 与 1 之间 |
| `--balance-iterations` | 80 | 各乘积网格共享的迭代次数上限，另计候选解的复核 |
| `--balance-history` | 4 | Anderson 混合保留的旧状态数，0 关闭混合 |
| `--balance-shift` | 0 | 仅用于更新的辅助传播衰减系数，范围 [0,1] |
| `--balance-refine` | 1 | 每半段空间求积区间数的正整数倍数 |
| `--balance-oversample` | 1 | 初始乘积采样点数的正整数倍数，随后向上取 2 的幂 |
| `--balance-doublings` | 2 | 乘积网格最多加倍几次。设 0 仍执行加倍复核，复核失败时不自动换网格 |
| `--balance-memory-mib` | 4096 | 主要工作数组的预估上限，0 取消检查。估计不含其他求解模式、文件缓存或分配器开销 |
| `--balance-tail` | 关闭 | 要求 $H>0$。冻结已收敛的非线性项，单独求解 $H+1$ 到 $2H$ 的一次响应 |

C++ 接口 [`solve_harmonic_balance`](../include/eonwave/harmonic_balance.hpp) 返回 `linear`、`bins`、`trace`、`verification` 和逐段 `budgets`。`signals`、`midpoint_area` 和 `endpoints` 与摄动解共用波形约定。`budgets` 按空间站号自 1 起排，每项的 `station` 指向相应输入站。

### 不收敛时

先核对单位、末端电阻解释及[压力工作点](mean-wall.md)。若迭代在高频振荡，可先试小幅正移位并增加迭代次数，比较一个较小 $H$ 的有、无移位解。若提示乘积复核失败，可增加初始过采样或允许加倍次数。若估计工作内存过大，先尝试减少历史长度。减少保留频带或空间求积也能节省内存，需要重新检查收敛。`--sites` 不缩小求解系统。

对不正半径、超临界状态、无效设置、复核失败或迭代耗尽，程序报错并停止。越界时的 `x` 表示距该管段近端的距离，单位为米。`phase` 是相对入口文件首样本的周期比例，离散网格写作样本号除以采样数。中间迭代越界也可能来自更新不稳定。当前模型不处理激波、管腔塌陷、非周期启动、Womersley 非定常摩擦或分叉局部损失。

## 方程与频域映射

基础流动方程见 [Boileau 等（2015）](https://doi.org/10.1002/cnm.2732)，Voigt 壁与 [Alastruey 等（2011）式 5](https://kclpure.kcl.ac.uk/ws/files/9602767/Alastruey_etal_2011_Pulse_wave_propagation_in_a_model_human_arterial_network.pdf)一致。逐频管树消元与摄动展开可参看 [Sazonov 与 Nithiarasu（2019）](https://pmc.ncbi.nlm.nih.gov/articles/PMC6748896/)。以下固定点拆分、预条件与功率投影项由本项目针对这组方程推导。

每段以线性直流中点静压 $P_*$ 为工作点，给定面积 $A_*$、弹性波速 $c_*$、壁时间 $\tau$ 及固定剖面指数 $\zeta$。令

$$
D=\rho c_*^2,\quad R=\frac{2\pi(\zeta+2)\mu}{A_*^2},\quad
r=1+d/2,\quad A=A_* r^2,\quad
q=Q/(A_* c_*),\quad U=c_*q/r^2.
$$

$P=P_*+D(d+\tau\partial_t d)$，$B=\rho U^2/2$，$J=P+B$。求解

$$
\partial_x Q=-\partial_t A,\qquad
\partial_x J=-\rho\partial_t U-RQ/r^4.
$$

连接处流量守恒，总压 $J$ 连续。末端对静压 $P$ 应用电阻或 RCR 阻抗，直流含给定流出压。在 $\partial_x J$ 中加回线性惯性与阻力，在 $\partial_x Q$ 中加回线性储存。对 $s=i2\pi h/T$，$[\,\cdot\,]_h$ 为 Fourier 系数，得到

$$
\begin{aligned}
\partial_x J_h+(\rho s/A_*+R)Q_h
 &= (\rho s/A_*)[Q(1-r^{-2})]_h+R[Q(1-r^{-4})]_h,\\
\partial_x Q_h+\frac{s A_*}{D(1+s\tau)}J_h
 &= \frac{s A_*}{D}\left(\frac{B_h}{1+s\tau}-\frac D4[d^2]_h\right).
\end{aligned}
$$

计算有理差时使用 $r^2-1=d(1+d/4)$，减小弱脉冲的消减误差。直流压力以相对工作点的增量传递，避免用两个很大的绝对压力之差恢复微小压力梯度。

[求解器](../src/harmonic_balance.cpp)从线性解出发，在各空间节点重建 $d,q$，计算右端并投影。沿两个传播方向用指数积分因子和六点 Gauss–Legendre 求积传播源项，再对[带源项管树](../src/second_order.cpp)回代。每半段初始区间数为 $\max(1,\lceil |\gamma_H| L/2\rceil)$。`--balance-refine` 加密求积时保持管段几何和工作点不变。

## 三种独立的收敛检查

**一、当前频带内的方程残差。** 记离散物理映射为 $G_M$，$M$ 为乘积采样数。对状态 $x=(d,q)$ 的每个空间位置、每个分量按双边谱计算 $\sqrt{|x_0|^2+2\sum_{h=1}^{H}|x_h|^2}$，再取全局最大值作为 $\|x\|$。报告 $\|G_M(x)-x\|/\|x_{\rm linear}\|$，分母为零时用 1。分量均已无量纲化。它不直接约束某条低流量分支的相对误差。

`balance_trace.csv` 中 `peak_id`、`peak_x_m` 和 `peak_field` 定位这一最大值所属管段、距近端的距离以及变量 $d$ 或 $q$。`dominant_h` 取该处残差平方贡献最大的阶数，`energy_fraction` 为其占比，包含直流并按双边谱计权。这一占比描述局部残差的组成，与机械功率无关。残差恰为零时五列留空。

迭代默认采用 [Walker 与 Ni（2011）的 Anderson 加速](https://doi.org/10.1137/10078356X)，用实内积、两遍正交化处理复谱残差差向量，去除近线性相关的方向。可选的移位思路受 [Erlangga、Vuik 与 Oosterlee 的移位预条件](https://doi.org/10.1016/j.apnum.2004.01.009)启发。具体做法是对正频率建立零入口流量增量的辅助树，保持特征阻抗 $Z_c$ 不变，将辅助传播常数改为 $\gamma+a$，$a=\eta|\gamma|$。用 $L$ 表示原线性系统，$S(P,Q)=(aZ_cQ,aP/Z_c)$，把原残差 $e$ 的两分量换回 $D(1+s\tau)e_d$ 和 $A_*c_*e_q$，以

$$
e' = e - (L+S)^{-1} S e
$$

构造更新与混合，再转回无量纲变量。直流不变。辅助衰减只参与迭代，报告和验收均用 $G_M$。例如 ADAN56 在每段 1 片、64 阶的测试中，无移位迭代出现超临界中间状态。$\eta=0.09$ 经 131 步通过。低阶时移位反而可能需要更多步。未证明该迭代对所有负载或振幅收敛。

**二、非线性乘积的采样误差。** 初始 $M$ 为大于等于 $\max(2,4H+1)$ 乘以过采样倍数的最小 2 的幂。平方项可扩展到 $2H$，有理函数 $r^{-2},r^{-4}$ 还含更高次。参考[谐波平衡与混叠综述](https://www.techscience.com/CMES/v137n2/53365/html)及 [Lindblad 等的过采样分析](https://link.springer.com/article/10.1007/s10915-022-01776-0)。固定倍数无法一般性地消除有理项的混叠。

残差首次达标后，令 $y=G_M(x)$，直接检验拟返回状态 $G_{2M}(y)-y$。若复核失败，再对同一 $y$ 检查 $G_M(y)-y$。仅当后者达标时才换到 $2M$，从 $y$ 继续并清空混合历史。否则继续原网格迭代。一次加倍通过只是对采样敏感性的检验。

**三、物理与几何分辨率。** 加倍乘积网格时 $K,H$ 和空间网格不变。分别提高响应频带、入口频带、段内求积和几何分片，比较波形、相位和下述功率项。再对时域基准独立检查网格、时间步和周期漂移。

## 哪些段值得扩频

[Lin 等（2023）](https://doi.org/10.1007/s10483-023-3047-6)利用非线性项的频谱选择谐波。本项目把同一思路用于诊断。在原网格上将已验证的 $d,q$ 谱补零至 $2H$，冻结上述两个右端和动压，使用加倍的乘积网格求出 $H+1$ 至 $2H$ 的激励。对这些新频率逐个建立线性传播和 RCR 阻抗，解一次带源项管树。保留分叉和负载条件，新增入口流量为零，移位系数也为零。

对于任一中点变量 $y$，带外试算值为 $\sqrt{2\sum_{h=H+1}^{2H}|\tilde y_h|^2}$。与相同单位的带内脉动 RMS 一起读取。直流占主导时不宜按整拍 RMS 缩放，带内脉动很小时也不宜只看比值。C++ 设 `BalanceSettings::probe_tail=true`，`BalanceSolution::tail[j]` 对应 $H+1+j$ 次。试算在内部乘积网格计算，阶数可超过原入口采样的 Nyquist 频率，不能当作额外的实测频带。

这次更新不会回写主解。它忽略新频率之间的反馈、对低频的反馈和 $2H$ 以上频率。[直管、硅胶管网与 ADAN56 的扩频对照](balance-validation.md#带外试算与真实扩频)表明，即使两个 RMS 很接近，相位也可能不同。应固定 `--drive-bins`，增大 `--bins`，用第二个收敛解复算重要测点。

## 在自己的管网上复算带宽

[`balance_sweep.py`](../tools/balance_sweep.py)只需 Python 标准库和命令行求解器。沿用本页示例的入口文件。`--` 后填写固定的求解器选项，`--bands` 为严格递增的响应阶数。默认迭代容差为 $10^{-9}$，可在分隔符前用 `--tolerance` 更改。

```sh
d=examples/alastruey2009
python3 tools/balance_sweep.py build/eon-periodic "$d/arteries.csv" "$d/loads.csv" \
  build/q55.csv results/sweep55 --bands 20 32 48 64 --drive-bins 20 -- \
  --rho 1050 --mu .004 --profile 9 --resistance total \
  --balance-shift .09 --balance-iterations 240 --balance-tail
```

`h20` 等目录保存每次独立求解的原始输出。脚本逐次检查输入频谱、加倍残差、相位界与全树功率。所有求解通过后写出 `balance-sweep.csv`，`balance-changes.csv` 按相邻频带和各较窄频带对最大频带给出所选中点的对照。失败时保留已完成的目录，未完成的计算不生成汇总。

- `dc_change` 是宽频带解减去窄频带解的均值差，保留符号。`retained_ac_change_rms` 为原有正频率系数之差的双边 RMS。加上均值差的平方后开方得到 `retained_change_rms`。
- `new_band_rms` 只计宽频带解新增的频率。它与 `retained_change_rms` 的平方和开方为 `total_change_rms`。可用时域整拍的差值直接复核。
- `change_pct` 以较宽解的整拍 RMS 为分母，`ac_change_pct` 对差值及分母都去均值。零分母留空。较宽解的脉动 RMS 不超过整拍的 $10^{-12}$ 时，脉动百分比也留空。

本例以 64 阶为参照，55 个实体管段中点的流量 `change_pct` 中位数在 20、32、48 阶分别为 0.420%、0.0413%、0.00364%，最大值为 1.555%、0.1586%、0.01264%。最宽解依然存在截断误差。

## 一拍内的半径和速度

`balance_trace.csv` 的极值取自离散采样。返回之前，在每个端点、中点和求积节点检查保留的 Fourier 多项式在**整拍连续相位**上满足 $r>0$ 和 $|U|/(c_*\sqrt{r})=|q|/r^{5/2}<1$。[区间检查实现](../src/balance_phase.hpp)包括跨过周期端点的区间。

角相位间距为 $\Delta$ 时，[线性插值余项](https://www.cs.ubc.ca/~ascher/ag_2012/ag_slides/chap11.pdf#page=17)不超过 $\Delta^2\max|f''|/8$。对 $r$ 的一、二阶导数取 $R_j=\sum_{h>0}h^j|d_h|$，对 $q$ 取 $Q_2=2\sum_{h>0}h^2|q_h|$。由两端半径和 $\Delta^2R_2/8$ 得 $r_-,r_+$。若 $r_->0$，以两端速度比最大值 $m$ 对 $\pm q-mr^{5/2}$ 应用同一余项，得到

$$
\max \frac{|q|}{r^{5/2}} \le m+
\frac{\Delta^2}{8r_-^{5/2}}\left[
Q_2 + m\sqrt{r_+}\left(\tfrac52r_+R_2+\tfrac{15}4R_1^2\right)\right].
$$

边界不明确时只在该区间二分，直接求 Fourier 多项式中点值。达到限制仍无法判定则停止。`radius_lower`、`speed_upper` 和 `phase_bisections` 分别是各管段的下界、上界和二分次数。公式按精确算术推导，浮点实现未做有向舍入。界不覆盖空间节点之间或带外频率。

## 逐段积分与功率

[积分检查](../src/balance_budget.hpp)在加倍网格上使用 $d,q$ 重建原方程。`mass_rms_m3_s` 和 `momentum_rms_pa` 是下述差值保留至 $H$ 次后的整拍 RMS，单位 m³/s 和 Pa。

$$
Q_{\rm in}-Q_{\rm out}-\int_0^L\partial_t A\,dx,\qquad
J_{\rm in}-J_{\rm out}-\int_0^L\left(\rho\partial_t U+RQ/r^4\right)\,dx .
$$

以 $\langle\cdot\rangle$ 表示周期均值，$\Pi_H$ 表示保留频带投影。由 $Q=AU$ 和周期分部积分，$\langle\rho Q\partial_t U\rangle=-\langle B\partial_t A\rangle$。而有限频带连续方程仅有 $\partial_x Q=-\Pi_H\partial_t A$。两项相消后剩余带外投影。总压功率通量的近端减远端为

$$
\begin{aligned}
\Delta\langle QJ\rangle
={}&\int_0^L R\langle Q^2/r^4\rangle\,dx
+\int_0^L D A_* \tau\langle r(\partial_t d)^2\rangle\,dx\\
&-\int_0^L\langle (I-\Pi_H)B\ (I-\Pi_H)\partial_t A\rangle\,dx
+\epsilon .
\end{aligned}
$$

左右依次为 `port_drop_w`、`drag_w`、`wall_w`、`projection_w` 和 `residual_w`，单位 W。首两项非负，第三项有符号，应与物理耗散分开。面积最高到 $2H$，因此第三项只需 $H<h\le2H$。功率复算逐段减去共同静压基准，利用入口与出口直流流量相等消去大压力偏置。树内分叉总压连续且流量守恒，求和后只剩外部端口。

## 末端负载吸收多少功率

`BalanceSolution::port_powers` 首项对应虚拟入口，随后按站号列出全部叶节点。沿下游为正，`mean_flow_m3_s` 为周期平均流量。每个端口的 `static_w` 使用相对共同流出压的静压 $p=P-P_{\rm out}$，因此所有端口同时改变绝对压力基准时可直接比较。`kinetic_w` 是有符号的动能通量 $\langle BQ\rangle$，回流时可为负。两者之和为 `total_w`。入口的 `total_w` 减去各出口的 `total_w` 应与所有管段的 `port_drop_w` 之和吻合。`static_ac_w` 是 $\langle (p-\bar p)(Q-\bar Q)\rangle$，已计入 `static_w`。

对 [Pfaller 等的三元件 Windkessel 电路](https://arxiv.org/pdf/2102.00107#page=2)，令 $p_c$ 为顺应性两端的压差，$Q_d$ 为远端电阻的流量。由 $Q=Q_d+C\partial_t p_c$、$p_c=R_dQ_d$ 与 $p=R_pQ+p_c$，可直接得到

$$
Q_{d,h}=\frac{Q_h}{1+i\omega_h R_d C},\qquad
pQ=R_pQ^2+R_d Q_d^2+\partial_t \left(Cp_c^2/2\right).
$$

整拍后储能回到初值。`series_w` 与 `distal_w` 分别是前两项均值，`stored_j` 给出 $\langle Cp_c^2/2\rangle$，单位 J。纯电阻的耗散全部记入 `series_w`。`load_rms_pa` 检查 $p-R_p Q-p_c$ 的整拍 RMS，`load_residual_w` 为静压功率减去电阻总耗散。入口没有末端负载，相关列留空。对照见[独立复算和硅胶管网](balance-validation.md)。
