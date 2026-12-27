# PWDB 公开波足时差为何会差几十毫秒

[Charlton 等（2019）](https://doi.org/10.1152/ajpheart.00218.2019)的 [PWDB v0.2.0](https://zenodo.org/records/3275625) 收录了 4,374 个模拟个体。每人 11 条路径。按[数据集的路径定义](pwdb-speed.md#从两个局部周期到传播时间)，用有效长度除以 `PWV_*` 得到待核对的公开波足时差。另用 `PWVt_*` 对照理论速度。两种参照来自同一套模拟。

**压力基线的通道顺序影响最大偏差，周期起点影响大量约 2 ms 的偏差。** 本次在[前次移位试验](pwdb-speed.md#公开波足时间的闭合与移位试验)的基础上继续查找原因。前次超过 10 ms 的 1,510 组全部涉及下文的交叉基线。重建起点后，48,114 组中有 46,763 组一次计算就能在 1 µs 内复现，仍有两组相差超过 1 ms。再用[连续化公式](pwdb-replay.md#从导出压力恢复计算输入)恢复 Pa，固定规则下 48,086 组在 1 µs 内吻合，最大绝对差为 0.296 ms。这个阈值用来识别计算约定，原始采样间隔是 2 ms。

[PWDB 方法说明](https://peterhcharlton.github.io/pwdb/algorithms.html)引用 [Gaddum 等（2013）](https://pubmed.ncbi.nlm.nih.gov/23817766/)的波足检测。以下对照进一步查看了作者仓库提交 `5a0d472` 的 `pwdb_v0.1` 代码与 v0.2.0 数据的一致性。本文的周期化简、规则比较、压力扰动和候选检验是本项目的分析。本项目另在 MATLAB R2024a 上运行该提交的四个时间算法文件。公开数据生成时的完整软件环境未知。

## 同一切线应与哪条基线相交

![颈和股动脉的切线、基线和独立零点试验](../validation/pwdb-transit.svg)

1. [成对预处理](https://github.com/peterhcharlton/pwdb/blob/5a0d472706b5f87fa1962fa5d1b8412f4e432315/pwdb_v0.1/pwdb_pwa.m#L151-L210)先将下游压力向右循环移位。若两起始样本之差为负，先加下游点数。取末尾时两个端点都包括在内，故相差 $d$ 点时实际移 $d+1$ 点。然后各取前 $n=\min(N_u,N_v)$ 点，在 Pa 下计算 $Y=(P+P_0)-\operatorname{linspace}(P_0,P_{n-1},n)$。归档脚本将各自结果重复五拍。
2. 按[上升窗](https://github.com/peterhcharlton/pwdb/blob/5a0d472706b5f87fa1962fa5d1b8412f4e432315/pwdb_v0.1/Additional%20Functions/TTAlgorithm1_11/14_12_19_Version09/TTAlgorithm.m#L119-L126)与[波谷搜索](https://github.com/peterhcharlton/pwdb/blob/5a0d472706b5f87fa1962fa5d1b8412f4e432315/pwdb_v0.1/Additional%20Functions/TTAlgorithm1_11/14_12_19_Version09/Find_Landmarks.m#L242-L276)，在主峰前半拍内找最陡上升段和最低点。用 $j_i$ 表示第 $i$ 条切线中心，$k_i$ 表示谷的位置。15 点回归的斜率为 $g_i$（Pa/点），均值为 $m_i$。两条上升段按[最近配对](https://github.com/peterhcharlton/pwdb/blob/5a0d472706b5f87fa1962fa5d1b8412f4e432315/pwdb_v0.1/Additional%20Functions/TTAlgorithm1_11/14_12_19_Version09/Find_Landmarks.m#L310-L396)放在同一周期分支。相对 $j_i$ 的交点偏移为

$$
b_i(X)=\frac{(X_{k_i-1}+X_{k_i}+X_{k_i+1})/3-m_i}{g_i}.
$$

3. [标志点函数](https://github.com/peterhcharlton/pwdb/blob/5a0d472706b5f87fa1962fa5d1b8412f4e432315/pwdb_v0.1/Additional%20Functions/TTAlgorithm1_11/14_12_19_Version09/Find_Landmarks.m#L414-L429)在上游谷位置减下游谷位置的中位数非负时交换两行。函数内部也交换信号，但[调用方](https://github.com/peterhcharlton/pwdb/blob/5a0d472706b5f87fa1962fa5d1b8412f4e432315/pwdb_v0.1/Additional%20Functions/TTAlgorithm1_11/14_12_19_Version09/TTAlgorithm.m#L145-L158)只接收标志点。接下来[交点函数](https://github.com/peterhcharlton/pwdb/blob/5a0d472706b5f87fa1962fa5d1b8412f4e432315/pwdb_v0.1/Additional%20Functions/TTAlgorithm1_11/14_12_19_Version09/PWV_Calulator_FTF.m#L7-L25)又在原先两条压力上按返回的位置读取三点均值。重复同一拍时，这相当于在 $k_v\le k_u$ 时将两条水平基线换到另一通道取值，斜率和谷位置仍属于原切线。最后中位时差为负时整体反号。

令 $\ell=j_v-j_u$ 为展开后的有符号样本差，$f_s=500$ Hz。**同通道**使用 $(\ell+b_v(Y_v)-b_u(Y_u))/f_s$，保留方向。**归档对照**在触发交换时使用 $|\ell+b_v(Y_u)-b_u(Y_v)|/f_s$，其余取同通道时差的绝对值。项目的 `eon-wave`、`eon-pwdb` 默认估计均保持独立，不根据公开值改变通道、长度或时钟。

- 在 117 号颈至股路径，两处波谷分别在第 −1、−6 点。两条切线各用自己的水平基线时，波足约在 5.54、126.89 ms。使用另一通道的水平基线后约在 −12.16、144.41 ms。两次的时差为 121.34 和 156.58 ms。
- [恢复起点与 Pa 后的 1,617 次交换](../validation/pwdb-transit-sensitivity.csv)使时差增加的中位数为 24.53 ms。固定标志点，给上游单独加 1 mmHg，同通道交点不变，交叉基线下取绝对值之前增加 $133.33(1/g_u+1/g_v)/500$ 秒，中位数 3.61 ms，P95 为 5.39 ms。两处同时加相同常数，两法均不变。[独立复核](../tools/pwdb_repeated.py)在 mmHg 和绝对秒上对原窗重新拟合，分别试验 0、+1 和 −1 mmHg。全库通过，交换组在该范围内均未跨零。
- 零点试验不改变搜索位置，意在隔离压力基准对交点的作用。它不能模拟噪声、传感器延迟或血压变化的生理响应。

## 仅用文件里的时刻判定跨拍

[导出时刻](https://github.com/peterhcharlton/pwdb/blob/5a0d472706b5f87fa1962fa5d1b8412f4e432315/pwdb_v0.1/export_pwdb.m#L251-L281)以主动脉根为零。设某站原始起点与根相差 $s$ 点，本拍长 $N$。存储时先算 $s/500$，若结果为负再加 $N/500$。在 binary64 中，先除后加有时会保留与直接相除不同的末位。对存储时刻 $o$，令 $k=\operatorname{round}(500o)$，以 $k$ 与 $k-N$ 分别重走两条分支，只保留能**逐位还原** $o$ 的取法。例如 357 点的一拍，0.094 s 对应 47，0.09399999999999997 s 对应 −310。两者四舍五入到采样网格后相同。

[恢复程序](../tools/pwdb_origins.py)只读各站点数、压力和模拟 PPG 的全精度起始时刻及配对关系，不读波形值、距离或速度。它使用另外两条约束。

- [PPG 起点](https://github.com/peterhcharlton/pwdb/blob/5a0d472706b5f87fa1962fa5d1b8412f4e432315/pwdb_v0.1/extract_pwdb_simulation_data.m#L353-L375)为压力的原始起点加上该拍内 PPG 第一次最低点的位置。因此 $0\le s_{\rm PPG}-s_P<N$。导出的 PPG 时刻可以晚于一整拍。
- 归档下游切片要求 $-N_v\le s_v-s_u<N_v$。只检查一条路径或要求全部路径共用各站的 $s_i$。在七个站中根部已知，最多有 64 种组合。即便一条路径两端拍长相等，它也能约束其他路径。

下游起点加减 $N_v$ 不影响循环移位。上游发生跨拍时，旋转相差 $N_u-N_v$ 点，所以只在拍长不同的 15,037 组中统计。[逐步检查](../validation/pwdb-transit-resolution.csv)得到以下结果。

| 可用起点 | 约束 | 直接相除 | 曾加一拍 | 两种都可 |
|---|---|---:|---:|---:|
| 压力 | 单站 | 13,118 | 1,705 | 214 |
| 压力 | 两站 | 13,267 | 1,705 | 65 |
| 压力 | 全部路径 | 13,267 | 1,768 | 2 |
| 压力和 PPG | 单站 | 13,246 | 1,758 | 33 |
| 压力和 PPG | 两站 | 13,269 | 1,758 | 10 |
| 压力和 PPG | 全部路径 | 13,269 | 1,768 | 0 |

例如，第 498 号的股动脉起点可为 62 或 −295，桡动脉起点为 −310。前者会让桡至股的下游切片相差 372 点，超出 357 点的一拍。第 212 和 1123 号则需要 PPG 才能消除歧义。[事后用标签交叉检查](../validation/pwdb-transit-origins.csv)也没有发现冲突。这里依赖该版 MAT 的计算顺序及浮点精度。对四舍五入的 CSV、重采样结果或其他设备直接套用会失效。

## 固定规则与候选集合分别计分

[固定规则比较](../validation/pwdb-transit-methods.csv)的时间误差对公开的 $L/\mathrm{PWV}$，速度误差对 `PWVt_*`。共 48,114 组，时差均为正且不短于一个采样间隔。

| 方法 | 1 µs 内 | 超过 1 ms | 超过 10 ms | 时间 MAE，ms | 速度 MAE，m/s |
|---|---:|---:|---:|---:|---:|
| `inclusive`，前次移位试验 | 34,126 | 3,495 | 1,510 | 0.91732 | 0.96690 |
| `paired`，各用本通道 | 43,517 | 3,360 | 1,525 | 0.95337 | 0.97125 |
| `nominal`，按归档通道顺序 | 45,059 | 1,770 | 2 | 0.07621 | 0.94589 |
| `clocked_paired`，恢复起点，各用本通道 | 45,196 | 1,617 | 1,527 | 0.88193 | 0.96899 |
| `clocked`，恢复起点，按归档通道顺序 | 46,763 | 2 | 2 | 0.00270 | 0.94354 |
| `history_paired`，再恢复 Pa，各用本通道 | 46,484 | 1,617 | 1,527 | 0.88126 | 0.96898 |
| `history`，再恢复 Pa，按归档通道顺序 | 48,086 | 0 | 0 | 0.000069 | 0.94349 |

前次试验以最大斜率前四分之一拍找谷。后六行都从主峰向前半拍搜索，并以 Pa 计算。选严格小于半拍的谷，在舍入量级的相同斜率中用时间较早者。`paired` 和 `nominal` 直接取导出压力起点之差。`clocked` 两行使用恢复的起点，这四种都直接用 mmHg 乘 133.33。`history` 两行还原了连续化时导出的 Pa。**复现公开数值和估计传播速度是不同的检验。** 各站波形和理论速度来自同一模拟，11 组路径还会共用个体和测点。本对照无法给出独立的测量准确度。

[候选生成](../tools/pwdb_transit.py)不接收任何参考标签。其余允许的分支由波形与算术产生。完成计算后，才检验某个候选时差与公开时差是否相差不超过 1 µs。

- 归档压力由 Pa 除以 133.33 而来。对去趋势时首尾参与最低点比较的拍，检查乘回去的值及两侧相邻双精度数。仅保留除回去后等于存储值且改变最低点选择的组合。1,323 组的匹配需要其他端点表示。
- 窗边恰为半拍时，用绝对秒相减可能落在严格不等式的任一侧。若该点不高于先前最低点，则另保留此谷。15 组匹配需要该边界。
- 距最大上升斜率不超过 $128\epsilon_{\rm mach}\max |Y|$ Pa/点的中心都保留。13 组需要另一中心。将系数改为 32 或 512，全库逐候选文件均相同。以上三项计数允许重叠。
- [只看成对压力](../validation/pwdb-transit.csv)时也考虑拍长不同且上游非根的两种移位，共 66,852 个候选，13,646 组的跨度超过 1 ms。[恢复起点](../validation/pwdb-transit-clocked.csv)后剩 52,101 个候选，每组 1–4 个。44,131 组只有一个候选，47,959 组只有一个候选与公开时间匹配。全部 48,114 组的集合均包含匹配，最大最近距离为 $3.24\times10^{-15}$ 秒以内。仅用同通道的候选能覆盖 46,497 组，另有 1,617 组需要交叉基线。候选覆盖率不能写成固定算法的一次命中率。

**仅修复起点后仍超过 1 ms 的两组差异都来自波谷排序。** 颈至踝第 520 号下游末点的两个 Pa 值为 10032.80786516854 和 10032.807865168541，均导出相同的 mmHg。去趋势后最低点落在第 0 或 −1 点，相对上游分别晚 1 点或同点。按归档顺序，时差为 181.337 或 226.417 ms，同通道时差仅相差 0.000069 ms。第 1141 号出现相同的次序变化，归档约定相差 47.857 ms。恢复起点后，同通道候选的全库最大跨度为 0.190 ms 以内。

加入整拍的[压力重建](pwdb-replay.md)后，两例均取到了会触发交换的 Pa 值。此时[全库候选](../validation/pwdb-transit-history.csv)缩减到 48,158 个。48,070 组各有一个候选，44 组各有两个，最多相隔 0.299 ms。后 44 组中，24 组涉及半拍边界，20 组涉及等斜率。固定规则与公开值相差超过 1 µs 的分别有 15 和 13 组。按公开值评分时有一组的两个候选都在 1 µs 以内。所有组均保留了与公开值匹配的候选。

## MATLAB 直接复核

另用 MATLAB R2024a（24.1.0.2537033）在同一批压力上进行了两次检验。输入均按前述步骤恢复 Pa 和移位，选择完成后才读入公开时差。

1. [独立窗口计算](../tools/check_pwdb_windows.m)只重算有两个候选的 44 组，窗口取五拍中最后一拍的主峰之前，以绝对秒比较半拍边界。每组的 15 点按时间倒序交给 `polyfit`，重新寻找最大斜率和交点。其他 48,070 组沿用唯一解。合计 48,102 组相差不超过 1 µs，最大差 0.23703 ms。[44 组明细](../validation/pwdb-window-cases.csv)保留了分支选择。固定用最后一拍，并不能保证与整段检测返回的第一对时间相同。
2. [原程序核对](../tools/check_pwdb_tt.m)将去趋势的波形重复五次，直接调用作者的 [TTAlgorithm](https://github.com/peterhcharlton/pwdb/blob/5a0d472706b5f87fa1962fa5d1b8412f4e432315/pwdb_v0.1/Additional%20Functions/TTAlgorithm1_11/14_12_19_Version09/TTAlgorithm.m)。按公开脚本取第一个时间。[全库结果](../validation/pwdb-transit-tt-all.csv)中，48,110 组距公开时差不超过 1 µs，最大差 45.221 µs。与固定周期规则比较，48,086 组在 1 µs 内。原程序的 48,114 个首值都在对应的候选集合内，最大最近距离小于 $2.89\times10^{-15}$ 秒。

即使重复同一拍，37 组返回的多个时差也有超过 1 µs 的极差，最大极差为 0.29846 ms 以内。以下四组的首值与公开值相差超过 1 µs，均有近似相等的最大斜率。第 593 号的两个路径共用股动脉。

| 路径 | 个体 | 首值减公开值，µs | 重复拍极差，µs |
|---|---:|---:|---:|
| 颈至股 | 593 | +17.639 | 17.639 |
| 桡至股 | 593 | +17.640 | <0.001 |
| 肱至股 | 3317 | −39.412 | 39.412 |
| 股至踝 | 2261 | +45.220 | 45.220 |

这里复核的是给定归档输入的时间检测程序。未重跑作者的血流模拟与全套导出程序，也不能仅凭这四处差异判定原始运行环境或唯一的舍入原因。

## 复算与局限

[独立五拍检验](../validation/pwdb-transit-repeat.csv)按 SciPy 峰突出度检查中间三拍是否各有一个主峰，用绝对秒的最小二乘复算上升切线。725 组颈至踝路径的两处最大斜率相距超过四分之一拍，最大为 0.311 拍，全部在第二次配对窗 0.35 拍内。复算所得时差到相同移位候选的最大距离小于 $5.25\times10^{-15}$ 秒。这项检查只覆盖单一主峰的重复拍及本版本的输入条件，无法验证真实多拍中的漏检、节律变化和异常搏动处理。

从项目根目录运行。离线测试仅读取[样例](../examples/pwdb/README.md)，需要 NumPy，`--scipy` 另做五拍及压力扰动检查。全库只需 `pwdb_data.mat`，脚本校验 SHA-256。图用 Matplotlib 和中文字体。数据由作者按 [PDDL 1.0](https://opendatacommons.org/licenses/pddl/1-0/) 发布。

```sh
python3 tests/pwdb_transit.py --scipy
python3 tools/validate_pwdb_transit.py "$DATA" build/transit --check
python3 tools/plot_pwdb_transit.py validation build/transit.svg
```

[复算脚本](../tools/validate_pwdb_transit.py)在新目录写入 `records.csv` 的逐对结果和 `candidates.csv` 的逐候选标志点，`retained` 表示该移位满足时钟约束。前者中 `*_origin` 为 0、1、−1，分别表示直接相除、曾加一拍、仍有两种可能。后者的 `wrapped` 表示是否应用另一移位，等长时只输出一种移位。`history.csv` 则保留已恢复起点及 Pa 的候选，文件内没有公开时差。`--check` 对比项目内八张 Python 汇总表。独立样例分别存放压力、起点和速度参考。

可选的 MATLAB 核对复用该目录。将 `TT_DIR` 指向[作者仓库这一版的目录](https://github.com/peterhcharlton/pwdb/tree/5a0d472706b5f87fa1962fa5d1b8412f4e432315/pwdb_v0.1/Additional%20Functions/TTAlgorithm1_11/14_12_19_Version09)，需另备 `TTAlgorithm.m`、`Cycle_Approximator.m`、`Find_Landmarks.m` 和 `PWV_Calulator_FTF.m`。本项目未分发这四个文件。若仅重算 44 组，可省去最后的 `'all'`。

```matlab
addpath('tools')
check_pwdb_windows(getenv('DATA'), fullfile('build','transit'))
check_pwdb_tt(getenv('DATA'), fullfile('build','transit'), getenv('TT_DIR'), 'all')
```
