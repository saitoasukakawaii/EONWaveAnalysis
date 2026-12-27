# 破口两侧的净输送、守恒与脉动功

同一处破口的两个截面可能给出相反的净输送。这里保留两个原始积分，逐步检查开口内的储量，再决定能否报告方向。以下算例全部为**合成三维计算**。其中的真腔、假腔和侧支都是几何标签。它们与 [TBADFlow 体外压力记录](tbadflow.md)没有病例对应关系。

## 从逐步体积表开始

在工程根目录运行以下命令。输出目录须为新目录。

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --target eon-wave
build/eon-wave --opening-ledger examples/ale/steps.csv audit-ports \
  --period .8 --cuts examples/ale/cuts.csv
```

[公共接口](../include/eonwave/opening.hpp)为 `audit_opening`。每次调用传入一拍中所有接受步。命令行按 `family,case,opening` 分组。文件可以交错排列不同组，每组内部须按步号连续递增，编号不必从 1 开始。周期以 s 计，允许非等步长。标识符由字母、数字、点、短横线、下划线组成。CSV 无引号、无千位分隔符。

| [步骤表](../examples/ale/steps.csv)必需列 | 物理意义 |
|---|---|
| `family,case,opening,cells,step` | 网格或试验族、工况、开口、开口内部的单元数、接受步号 |
| `phase_s,dt_s` | 步末相位和本步长度。第一步的相位等于步长，最后一步相位等于周期 |
| `entry_interior,exit_interior` | 两个切面上不在无滑移边缘的独立 P1 速度节点数 |
| `volume_before_m3,volume_after_m3` | 开口控制体在步初、步末的体积 |
| `div_m3` | 步末速度散度在步末体积上的积分乘以步长 |
| 三个前缀 `entry,exit,wall` 各接 `_spatial_m3,_mesh_end_m3,_swept_m3` | 依次为流体空间通量乘步长、步末面积下的网格通量乘步长、整步几何扫掠体积。全部带符号 |

示例的两切面都以真腔指向假腔为正，壁取控制体外法向。所有 `_m3` 列均为**体积**。程序重算相对输送、变化量和余额，并检查表中存在的相应冗余列。输入不连续、量纲混用导致积分关系不符、独立求积检查超限、缺失相位和非有限数均会报错。

可选的 `--cuts` 读取[同一批切面的压力](../examples/ale/cuts.csv)。必需列为 `family,case,opening,step,phase_s,entry_pa,exit_pa`，压力取瞬时面积平均。`entry_nonuniform_w,exit_nonuniform_w` 可同时提供或同时省略。脚本额外记录面积、中心、独立积分误差和跨拍漂移。`area_error_m2`、`pressure_error_pa` 若存在，必须为同一离散场两次积分的非负绝对差，分别小于 $10^{-15}$ m² 和 $10^{-9}$ Pa。它们只检验求积一致性。

| 输出 | 读法 |
|---|---|
| `report.md` | 逐项列出两个净量、阈值、方向和原因。跨网格运行时先列出综合判向结果，再给各组原值 |
| `openings.csv` | 两侧各列正、反向体积均为非负数，净量等于正向减反向。包含分配范围、阈值和判定原因 |
| `opening_steps.csv` | 每步相对体积、储量变化、带符号余额、散度、几何项和两个积分恒等式误差 |
| `opening_power.csv` | 提供切面压力时，输出均压差、压差 RMS、均流量、直流功、脉动功和面内修正，单位 Pa、m³/s、W |
| `opening_spectrum.csv` | 仅含等步长组的复系数及单边功率贡献，含直流与适用时的 Nyquist 项 |
| `opening_envelope.csv` | 启用 `--compare-families` 后，按工况和开口汇总各套网格的净量范围、最小余量和方向 |
| `opening_law.csv, opening_law_steps.csv` | 联用 `--cuts` 和 `--fit-law` 后，输出[三种流量下的非负孔口定律](ale-law.md)、均压可行区间、误差下界和逐步回代结果 |

### 比较同一处开口

```sh
build/eon-wave --opening-ledger examples/ale/extra-steps.csv audit-grids \
  --period .8 --cuts examples/ale/extra-cuts.csv --compare-families
```

此时每个 `case,opening` 至少须有两个 `family`。调用者须保证分组对应相同物理条件、几何位置和周期。若提供参考中心坐标，程序会拒绝组内位置变化。原始档案中既有居中小孔，也有偏移小孔，请用单独的加密组演示此功能。

步骤表或切面表中可同时给出 `entry_last_change_m3_s,exit_last_change_m3_s`，即本拍减前一拍在相同相位的流量差。按步长分别积分后，取两个绝对值中较大者 $d$。跨网格检查把每组的剩余量降为 $m-d$，缺记录时仅用 $m$ 并留空漂移列。`min_margin_fraction` 为各网格 $(m-d)/B$ 的最小值，若任一网格总交换为零则留空。库函数 `compare_openings` 接受由 `audit_opening` 生成的 `OpeningSummary` 数组。

`changed_direction` 表示存在两个方向相反且各自通过的网格，`unresolved_member` 表示至少有一组自身未定，`beat_drift` 表示跨拍漂移耗尽了某组的余量。只有所有成员均通过且同向时才报告 `consistent`。单网格结论和漂移仍逐项列在 `openings.csv`。

## 区分几何守恒和流体守恒

记本步开始和结束的体积差为 $\Delta V=V_n-V_{n-1}$。两切面的相对输送记为 $e,x$，壁面外流为 $w$。后向欧拉（BE）在步末面上对 $(u-v_m)\cdot n$ 积分再乘 $\Delta t$。$M_f$ 是同一面积下的网格运动量，$S_f$ 是沿顶点轨迹得到的扫掠体积。检查下列三个量，单位均为 m³。

$$
r=\Delta V-e+x+w,\qquad
g=\Delta V+M_e-M_x-M_w,\qquad
\epsilon_G=\Delta V+S_e-S_x-S_w .
$$

$\epsilon_G$ 应接近算术误差。由散度定理，$r-g=\Delta t\int_{V_n}\nabla\cdot u_n\,dV$。线性移动的三角面具有随时间二次变化的有向面积，$g$ 可以非零。将 $M$ 换成 $S$ 会改变被检查的离散方程。方法背景见 [Étienne 等关于 ALE 几何守恒的讨论](https://doi.org/10.1016/j.jcp.2008.11.032)。

[四面体复算](../tools/moving_volume.py)先通过单元邻接重建表面，随后核对标签、所属单元和方向。面积向量在时间上用两点 Gauss 积分，速度散度由体积行列式的方向导数获得。与原求解器的截面表独立。19 次历史计算的末拍共 35 个开口、760 个开口步。与原始截面积分的最大步体积差为 $9.93\times10^{-24}$ m³，最大 $|\epsilon_G|$ 为 $2.45\times10^{-23}$ m³ 以内，最大散度恒等式误差为 $5.38\times10^{-24}$ m³ 以内。切面压力复核差低于 $1.14\times10^{-13}$ Pa。这些小数值说明积分相符，原始 $r$ 仍可能影响流向。

## 判向与误差带

令 $E=\sum e$、$X=\sum x$、$B=\max(\sum |e|,\sum |x|)$。用下式对较弱一侧施加完整的逐步绝对失衡量。

$$
L=\sum |r|+a+bB+64\epsilon_{\rm mach}\sum s_n,\qquad
m=\max(\min(E,X),-\max(E,X))-L .
$$

$s_n$ 取当步两体积及九个有向面体积绝对值的最大值。`--net-atol` 默认为 $a=10^{-15}$ m³，`--net-rtol` 默认为 $b=0$，可在 $[0,1]$ 内改变。前者是小算例的数值下限，使用实测输入应另行给出测量误差。该规则用于敏感性检查，不提供统计置信区间。

- 只有两个切面均有内部速度节点且 $m>0$ 时，才报告 `forward` 或 `reverse`。
- `rim_only` 表示至少一侧只含无滑移边缘节点。`opposite_faces` 表示两侧净量异号。`within_tolerance` 包含零值和恰等于阈值的情况。
- `critical_rtol` 固定 $a$，给出首次失去方向的相对容差。原本未定时为 0，零总交换或缺少内部节点时留空。将报告值原样传回也会判为未定。
- `split_*` 单独列出最小绝对改动下可取的范围。每步可取 $e'=e+\lambda r,\ x'=x-(1-\lambda)r$，$0\le\lambda\le1$。两个边际区间相关。它们不改变上面使用的原始值。

[历史结果](../validation/ale-volume.csv)中 5 个开口未定。两个粗网格小孔只含边缘节点，另两个小近端开口的弱侧输送落在误差带内。剩下一个为 `tbad-yz / true_branch / distal`。真腔侧 +0.001581 mL，假腔侧 −0.000506 mL，绝对失衡量 0.002424 mL。把相对容差从 0 改为 1% 时，未定的 5 组不变。近端封堵工况仅有远端一行。

## 压力功与频率

每步取两切面均压的中点为压力基准。记 $q=(e+x)/(2\Delta t)$ 和 $\Delta p=\bar p_e-\bar p_x$。该 $q$ 只用于计算功，判向始终使用两份输送。以步长为权重取一拍平均。

$$
P_0=\langle\Delta p\rangle\langle q\rangle,\qquad
P_{\rm ac}=\langle(\Delta p-\langle\Delta p\rangle)(q-\langle q\rangle)\rangle .
$$

若 $C_f=\int_f (p-\bar p_f)(u-v_m)\cdot n_f\,dA$ 两侧都有记录，则切面相对压力功为 $P_0+P_{\rm ac}+\langle C_e-C_x\rangle$。三角形上用一致 P1 质量矩阵精确积两个线性量的乘积。缺少 $C_f$ 时 `nonuniform_w,total_w` 留空。压力基准改变时，未闭合的局部相对功也可能改变。完整能量式另含壁面功、网格功和散度项。

等步长 $N$ 点的复系数采用 $\exp(-2\pi iht/T)/N$，第一个输入相位是 $\Delta t$，最后一点等价于 0。每个频率记录 $\gamma_h\widehat{\Delta p}_h\widehat q_h^*$ 的实部和虚部。直流与偶数长度的 Nyquist 项取 $\gamma_h=1$，其余取 2。实部之和等于均匀压力项 $P_0+P_{\rm ac}$。虚部按压力乘流量共轭定义。频率范围止于采样带宽，不能由此恢复未采样的高频。

[侧支接真腔](../validation/ale-power.csv)时，远端平均压差 −0.006035 Pa，两侧净输送却为 +0.008159 和 +0.006479 mL。直流功 −0.0552 nW，脉动功 +4.1133 nW，其中 1.25 和 2.50 Hz 分别贡献 2.6172 和 1.3336 nW。面内修正 +0.6439 nW，总计 +4.7019 nW。平均压差符号不足以判定输送方向，正的切面功也不能单独代表黏性耗散。

[三维离散方程与能量](ale-weak.md) · [网格与顶点编号](ale-refinement.md) · [双腔图模型对照](ale-graph.md) · [原始数据来源和复算](../examples/ale/README.md)
