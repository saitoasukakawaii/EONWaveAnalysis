# PWDB 局部波速与路径波速

[Charlton 等（2019）](https://doi.org/10.1152/ajpheart.00218.2019)的 [PWDB v0.2.0](https://zenodo.org/records/3275625) 是模拟数据。4,374 个虚拟个体各有 13 处测量。这里分别比较三类量。

1. 由**测点处设定半径和材料系数**推得的局部舒张波速 $c_d$，用于检查单点压力、速度、面积算法。
2. 由**沿途传播时间之差**得到的路径速度，按数据集的 `PWVt_*` 定义作参考。
3. 从波形检测到的**波足时差**得到的速度，包括公开的 `PWV_*` 和本项目的估计。两者均可能受到波形、取点和时钟约定影响。

三者的参考并不独立。研究中未用公开的速度、时差或组别标签校准检测窗口、重排测点或调整路径长。

## 数据和单位

从项目目录运行。轻量版只需构建 C++ 程序。整库复算需要 NumPy、SciPy，以及下载页中原始的 `pwdb_data.mat` 和 `pwdb_pw_indices.csv`。程序会核对 SHA-256，复算目录应当不存在。

```sh
build/eon-pwdb --pua --bins 20 --timing-bound .001 < examples/pwdb/PUA.csv > build/local.csv
build/eon-pwdb --paths examples/pwdb/paths.csv --timing-bound .001 < build/local.csv > build/paths.csv
python3 tools/pwdb_pua.py /path/to/pwdb/pwdb_data.mat Carotid Radial --subjects 1 4374 > build/two.csv
build/eon-pwdb --pua < build/two.csv > build/two-results.csv
python3 tools/validate_pwdb_wall.py build/eon-pwdb /path/to/pwdb build/pwdb-wall --check
python3 tools/validate_pwdb_speed.py /path/to/pwdb build/pwdb-wall/measurements.csv build/pwdb-speed --check
python3 tools/plot_pwdb_wall.py validation build/wall.svg
python3 tools/plot_pwdb_speed.py validation build/speed.svg
```

[转换器](../tools/pwdb_pua.py)生成 `site,subject,onset_s,reference_area_m2,density_kg_m3,c_ref_m_s,p1,u1,a1,p2,u2,a2,...`。每一行是一个测点、一名个体的半开周期。`subject` 从 1 起，`onset_s` 为原记录相对时刻。后三列一组，分别是 mmHg、m/s、m²，500 Hz。允许末尾整组三列为空或 NaN。其他缺失、不完整三元组、重复键、非正面积和不一致的通道起点均报错。MAT 导出压力按每 mmHg 为 133.33 Pa 还原。跨测点的拍长可能相差 1 至 2 个采样间隔，不为配表而插值。

**面积单位核验**。原始 `data.waves.units.A` 字面值为 `m3`。将数值当作 m² 后，以 $Q=A U$ 计算最小、最大、平均和每拍积分。与独立 CSV 的 `Qmin`、`Qmax`、`Qmean`、`Qtotal` 比较，全部 227,448 项在五位有效数字舍入界内。主动脉根部各拍的 $10^6\sum AU/500$ 与 MAT 的 `SV` 相差至多 $1.5\times10^{-14}$ mL。见[逐站核验](../validation/pwdb-units.csv)。该解释限定于已核对的版本，源文件未作修改。

[作者的站位表](https://github.com/peterhcharlton/pwdb/blob/5a0d472706b5f87fa1962fa5d1b8412f4e432315/pwdb_v0.1/pwdb_pwa.m#L466-L468)给出一基段号和轴向比例。用入口与出口半径线性插值得 $R_d$，$A_0=\pi R_d^2$。`k1,k2,k3,b0,b1` 从 CGS 转成 SI，乘数依次为 0.1、100、0.1、0.001、0.00001，密度已是 kg/m³。按[论文式 2–4](https://kclpure.kcl.ac.uk/portal/files/117870273/Charlton_et_al._Modeling_arterial_pulse_waves_in_healthy_aging_a_database_for_in_silico_evaluation_of_hemodynamics_and_pulse_wave_inde.pdf#page=6)和平方根壁面关系计算

$$
c_d^2=\frac{2}{3\rho}(k_1 e^{k_2 R_d}+k_3),\quad
\beta=2\rho c_d^2\sqrt{A_0},\quad
\Gamma=b_0+\frac{b_1}{2R_d},\qquad \tau=\frac{2\Gamma}{\beta}.
$$

**短段的处理会改变结论。** [公开参数表的 `some` 分支](https://github.com/peterhcharlton/pwdb/blob/5a0d472706b5f87fa1962fa5d1b8412f4e432315/pwdb_v0.1/calculate_pwdb_input_parameters.m#L2376-L2386)设阈值为 11 mm。[写入求解器输入的实作](https://github.com/peterhcharlton/pwdb/blob/5a0d472706b5f87fa1962fa5d1b8412f4e432315/pwdb_v0.1/create_input_files_for_a_simulation.m#L375-L427)只为段长严格超过阈值的血管提供黏性系数。上式所得 `law` 保留连续半径关系，`script` 对短段设 $\Gamma=\tau=0$。MAT 未直接保存这一开关。这里将公开生成逻辑与数据对照，不假定公开脚本的每处细节都与下载版本相同。

## 单点估计

[局部波速方法](local-speed.md)采用 [Alastruey（2011），式 4–9](https://doi.org/10.1016/j.jbiomech.2010.12.002)。[压力–面积回归](wall-fit.md)的主频带为 20 阶，无额外平滑。每条波形另用 NumPy 的逆 FFT 合成带限的 $P,x,\dot x$，在时域用 `lstsq` 独立拟合，并对 $\dot A$ 的压力功直接求和。与 C++ 对照，刚度最大相对差小于 $2.1\times10^{-14}$，黏弹时间最大绝对差小于 $1.6\times10^{-15}$ 秒。独立判据和各编译器实测误差见[验证脚本](../tools/validate_pwdb_wall.py)的运行输出。

![波速、黏性与时钟可辨性](../validation/pwdb-wall.svg)

[逐测点误差和可用率](../validation/pwdb-local.csv)保留所有有效结果，并在九种量都可计算的 44,762 条记录上复算。平均绝对误差（MAE）的单位为 m/s，参照统一为 $c_d$。

| 方法 | 可用 / 56,862 | 各自样本 MAE | 共同样本 MAE |
|---|---:|---:|---:|
| PU | 51,463 | 2.7630 | 2.0155 |
| 全拍平方和 | 56,862 | 3.2482 | 2.1437 |
| lnDU | 46,704 | 1.2443 | 1.2270 |
| QA | 47,340 | 1.2225 | 1.1955 |
| PU 和 lnDU 平均 | 46,595 | 0.5704 | 0.5327 |
| D²P 舒张晚期 | 56,382 | 0.1055 | 0.1069 |
| D²P 全拍 | 55,180 | 0.0625 | 0.0619 |
| 平方根壁，参考面积 | 56,862 | 0.00239 | 0.00201 |
| 平方根壁，平均直径工作点 | 56,862 | 0.0548 | 0.0561 |

- 参考面积、密度和生成模型结构已知，平方根壁回归具有结构性优势。平均直径工作点对应另一负荷状态。两者的差值不能用于判定真实人体的估计精度。
- [早期波强比分组](../validation/pwdb-reflection.csv)限于 PU 和 lnDU 均可用者。比值在 0.01 到 0.1 之间的 21,050 条中有 9,458 条 PU 拟合的 $R^2\ge0.999$，该组 PU 相对误差中位数仍为 +42.66%。分组依赖输入 $c_d$，不能作为独立的反射测量。
- [壁面参数表](../validation/pwdb-wall.csv)并列 3、20、100 阶。髂分叉位于第 41 段出口。该段全库均为 10 mm，按短段开关应取零，若只用半径公式则中位数为 0.977 ms。20 阶回归的 $\tau$ 中位数为 0.00198 ms，4,366 条的绝对值小于半径公式值的 5%，全站有 1,165 条微小负值。换为 3 或 100 阶时，估计中位数仍小于 0.003 ms。以半径公式为分母的列均标有 `law`，避免除以零。
- [固定黏性对照](../validation/pwdb-material.csv)保留拟合的截距和弹性斜率，仅改变 $D$，相对残差的平方增加 $(D-D_{\rm fit})^2\|\dot x\|^2/\|P_{\rm AC}\|^2$。髂分叉的 4,374 条记录全部在零黏性下残差更小，中位数从半径公式的 1.2075% 降到 0.00333%。其余 12 处均长于 11 mm，52,488 条记录全部在半径公式下残差更小。该对照支持短段开关的解释。桡动脉按脚本固定参数时残差中位数仍有 1.56%，不能据此确认逐段参数精确恢复。
- ±1 ms 是敏感性试验。主动脉根部和髂分叉全站均出现实际移位后变号，桡动脉、指动脉在整个区间保持为正。该假设不代表数据已检测出时钟失准。

**压力基线**。[输入生成器](https://github.com/peterhcharlton/pwdb/blob/5a0d472706b5f87fa1962fa5d1b8412f4e432315/pwdb_v0.1/create_input_files_for_a_simulation.m#L344-L352)用配置的舒张压写入 `Pext`。这里取全精度 `data.config.dbp`（Pa）作参照。按给定面积回推的零速率压力与此配置的总体 MAE 为 2.68 Pa，直接使用当地压力最低点则为 951.83 Pa。测点最低压力受到传播与反射影响。56,862 条中有 42,085 条的参考面积在采样面积范围内，另 14,777 条涉及外推。求解器输入文件的数值格式、几何取点与模拟误差均可影响回推结果。[基线核验表](../validation/pwdb-reference.csv)列出各站的误差、覆盖率和时差区间宽度。此对照检查的是给定几何和模型的自洽性。

## 从两个局部周期到传播时间

![路径与时差的对照](../validation/pwdb-speed.svg)

[计算脚本](../tools/validate_pwdb_speed.py)逐段核对入口与出口节点。按[作者路径定义](https://github.com/peterhcharlton/pwdb/blob/5a0d472706b5f87fa1962fa5d1b8412f4e432315/pwdb_v0.1/pwdb_pwa.m#L117-L162)，两测点 $u,v$ 使用 $L=L_v-L_u$，其中 $L_i$ 是根部至测点的累计长度，包括最后一段的测点比例。跨分支时它是根部距离之差，不能解释为血液直接从测点 $u$ 流至 $v$。单个 `a` 为主动脉根至髂分叉，其余字母 `c,b,r,f,a` 分别为颈、肱、桡、股和踝部的胫前动脉测点。

- `theory` 用原始 `PWVt_*` 反推参考时间 $L/\mathrm{PWVt}$。[作者的理论计算](https://github.com/peterhcharlton/pwdb/blob/5a0d472706b5f87fa1962fa5d1b8412f4e432315/pwdb_v0.1/pwdb_pwa.m#L376-L455)取模拟后不同位置的平均截面积，换算半径，再细分求传播时间。`prescribed` 用模型输入半径线性变径，对每条根部路径积分 $\int dx/c_d(x)$ 后相减。16 点与 32 点 Gauss–Legendre 积分的根部路径时间最大差 $8.33\times10^{-17}$ 秒。两种几何口径所得路径波速平均绝对差 0.0353 m/s。
- `published` 保留数据库 `PWV_*` 的波足速度。`foot` 为本项目的[压力波足](pulse.md)。每条局部压力记录有自己的拍长 $T_i=n_i/500$、[起始时间](https://github.com/peterhcharlton/pwdb/blob/5a0d472706b5f87fa1962fa5d1b8412f4e432315/pwdb_v0.1/export_pwdb.m#L265-L281) $o_i$ 和局部波足 $f_i$。令 $r(t,T)$ 为减去最近整数周期后的有符号差，先令 $s_i=o_i+r(f_i,T_i)$，再计算 $\Delta t=r(s_v-s_u,T_{\rm root})$。假设波足位于裁剪起点附近。`raw_cycle` 跳过局部有符号展开，仅在最后取余。四条颈动脉起始的路径各有 95 个个体受此影响。
- `onset` 仅用起点之差，`no_origin` 仅用局部波足之差，均用于排查时间约定。48,114 个体路径中，33,077 组等拍长。`foot` 均能给出速度，`no_origin` 只有 42,147 组满足速度条件，混用时钟会造成很大的偏差。同一测点的起始时间与波形截取有共同来源。
- 时间保留符号。要求至少一个采样间隔、严格大于声明的相对时差且小于半周期，才算 $L/\Delta t$。对 $\pm b$ 的时差，速度区间为 $[L/(\Delta t+b), L/(\Delta t-b)]$，端点仍需满足采样条件。[路径表](../validation/pwdb-paths.csv)中最大相对上偏为 $b/(\Delta t-b)$。`rf` 的有效距离只有 0.0775 m，最短时间 6.456 ms，1 ms 相对时差可引起 18.33% 的变化，242 个个体超过 10%。`cf` 同一试验下最大 2.23%。

[全部结果](../validation/pwdb-speed.csv)分别保留相对理论速度的误差，及与公开波足时间的差值。公开波足与本项目波足在 11 条路径上相对理论速度的总体 MAE 分别为 0.9435、1.1430 m/s。在主动脉路径上两者为 0.2461、0.1440 m/s，在颈至股路径上为 0.2662、0.4613 m/s。各路径含同一批虚拟个体，不能当成独立的 48,114 名受试者。

上述 `foot` 的时钟约定和误差区间可用 [`eon-pwdb --paths`](pwdb-paths.md) 直接复算。若用恢复的有符号起点，保持同一波足和共同拍长，3,738 组的时差在所有可行组合下都会改变，另 144 组取决于起点分支。[分组结果](../validation/pwdb-path-groups.csv)按个体保留同一组起点。

## 公开波足时间的闭合与移位试验

[PWDB 的算法说明](https://peterhcharlton.github.io/pwdb/algorithms.html)采用 [Gaddum 等（2013）](https://doi.org/10.1007/s10439-013-0854-y)的波足时间算法。[逐对处理脚本](https://github.com/peterhcharlton/pwdb/blob/5a0d472706b5f87fa1962fa5d1b8412f4e432315/pwdb_v0.1/pwdb_pwa.m#L162-L210)中，取下游数组最后一段时包含两个端点，因此延迟为 $d$ 个样本时被挪到开头的有 $d+1$ 个样本。用以下独立对照检验这一约定。

1. `tangent` 在每个原始周期用 15 点直线寻找最大上升斜率，用其前四分之一周期内最低点及相邻两点的均值作水平基线，求交点并恢复物理起点。15 点拟合和三点水平参照分别来自公开 [TTAlgorithm 的窗口](https://github.com/peterhcharlton/pwdb/blob/5a0d472706b5f87fa1962fa5d1b8412f4e432315/pwdb_v0.1/Additional%20Functions/TTAlgorithm1_11/14_12_19_Version09/TTAlgorithm.m#L119-L126)与[波足交点](https://github.com/peterhcharlton/pwdb/blob/5a0d472706b5f87fa1962fa5d1b8412f4e432315/pwdb_v0.1/Additional%20Functions/TTAlgorithm1_11/14_12_19_Version09/PWV_Calulator_FTF.m#L11-L23)。这里使用单周期全局斜率和有符号时差，与原程序的多拍检测和配对不同。
2. `pair` 和 `inclusive` 先将下游分别循环右移 $d$ 与 $d+1$ 个样本，$d$ 为两起点之差乘 500 后取整。然后截到较短拍长，各自减去连接两端的线性趋势，再算切线交点的时差。两种设置都保留，原始标签不作改写。与公开值反推时间相差不超过 1 微秒的记录从 687 增至 34,126，平均绝对时差从 2.824 降至 0.917 ms。
3. 若各站各有一个到达时刻，则任意三站应满足 $\Delta t_{ij}+\Delta t_{jk}-\Delta t_{ik}=0$，前提是选在同一周期分支。[十个三角组合](../validation/pwdb-closure.csv)中，由理论速度反推的时差可在舍入精度内闭合，公开波足反推的有符号闭合差中位数在 2.014–2.025 ms 之间，接近一个采样间隔。逐对截断、去趋势与基线选择也会破坏单站时钟的可加性。
4. `inclusive` 仍有 1,510 组比公开时间早超过 10 ms，其中 1,282 组上下游点数相等。按下游原始压力第一最低点相对起点的有符号时间，小于 −30 ms 的 1,862 组中有 1,505 组大偏差。此分组为观察后检查。将基线改为峰前半周期最低点、取消去趋势、去趋势前同时重切半拍，原有大偏差分别保留 1,510、1,510、1,508 组，另各增加 15、2、1 组。详见[分路径计数](../validation/pwdb-path-outliers.csv)。这些试验说明单个移位或基线选择无法解释所有离群值。

进一步[追踪归档函数间的通道顺序](pwdb-transit.md)，发现上述 1,510 组都需要考虑标志点交换后水平基线来自另一通道的情况。恢复跨拍信息后，超过 10 ms 的偏差剩 2 组。两组均涉及最低点判定。再用[连续化公式恢复 Pa](pwdb-replay.md)，固定规则下所有偏差均小于 0.296 ms。直接运行作者的时间算法，最大差为 45.221 µs 以内。对归档程序的复算与上文 `foot` 波足估计单独报告。

个体结果位于复算目录的 `measurements.csv` 和 `path-times.csv`，后者逐项保留单位为秒的时间。图表仅用归档汇总及离线例子绘制。[离线测试](../tests/pwdb_paths.py)包含恒定半径解析解、变径积分、部分段、断路、波足跨零和端点趋势的反例。
