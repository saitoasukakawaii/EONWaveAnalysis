# PWDB 单拍复算与选点稳定性

[Charlton 等（2019）表 A3](https://pmc.ncbi.nlm.nih.gov/articles/PMC6879924/)说明如何定位压力波的标志点。[上一轮比较](pwdb-landmarks.md)中，四种 P1in 回退规则都不能完全复现 [PWDB v0.2.0](https://zenodo.org/records/3275625)。双精度输入加归档回退后，仍有 27 条增强指数相差超过 10 个百分点。追查这些记录后发现，除了峰谷定义，**输入压力的最后几位和导数的运算顺序也会改变选点**。

`eon-pwdb --a3-replay` 专门检查这个版本的原始模拟输出。它同时运行两次选点，第一次按公开程序的浮点顺序，第二次以整数判定同一信号上的极值。两次均在同一组压力上读取增强压 $AP=P_{\rm 2pk}-P_{\rm 1in}$ 和增强指数 $AIx=AP/PP$。常规 `--a3`、`--a3-archive`、双峰与肩峰估计保持各自口径。

![腹主动脉和颈动脉的两个符号反转](../validation/pwdb-replay.svg)

## 试用与结果判读

```sh
build/eon-pwdb --a3-replay < examples/pwdb/PWs_precise_P.csv > build/replay.csv
python3 tools/pwdb_mat.py "$DATA/PWs_mat.zip" Carotid | build/eon-pwdb --a3-replay > build/carotid-replay.csv
```

输入列为 `Subject Number,pt1,pt2,...`。须保留 MAT 文件的原始样本顺序、完整一拍和双精度 mmHg 读数，频率为 500 Hz。`pwdb_mat.py` 只改变存储格式。对原始五位有效数字的 CSV，使用[常规分析选项](pwdb-landmarks.md#直接试用)。复算模式会检查每一个数能否原样导回，不符合条件时报错退出，此轮部分输出应丢弃。

| 输出 | 含义 |
|---|---|
| `a3_status` | `resolved` 表示顺序正常。`archive_only` 仍返回供核对的归档值，峰序或时序异常。其余表示缺失，AP 和 AIx 留空 |
| `a3_*_s`、`replay_f_s`、`replay_dia_s` | 相对文件首样本的秒数。公开表的时间从最低点算起，两者的差需按当地拍长取模 |
| `a3_filter`、`a3_p1_fallback`、`a3_p1_method` | `history` 表示重建的原始压力，`archive` 表示 P1 回退族。实际采用 `d1`、`d4` 或 `last_d4` |
| `replay_ramp_pa`、`replay_changed_samples` | 最后一个点的连续化修正量，及与直接乘 133.33 相比有多少个 Pa 读数不同 |
| `replay_minima` | 原始一拍中与全拍最低压力相等的样本数，计数不包含末尾补点。归档复算选第一次出现的位置 |
| `replay_order`、`grid_order` | 常规次序为 `ordered`。异常时说明 `early_e`、`pair_order` 或 `rise_order`，未完成定位时留空 |
| `grid_status`、`grid_p1_method`、`grid_*_s` | 整数比较的状态、回退路径和六个标志点 |
| `a3_ap_mmhg`、`grid_ap_mmhg` | 分别按浮点与整数选点读取的增强压，单位 mmHg |
| `a3_aix_ratio`、`grid_aix_ratio`、`grid_delta_aix_ratio` | 两者的增强指数及整数减浮点的差，以比值表示。差值乘 100 为百分点，任一路缺失时不报告差值 |
| `replay_change` | `landmark` 表示六个点至少一个移动，`same` 表示六点相同，`availability` 表示仅一路可算，`missing` 表示均缺失 |

[全库复核](../validation/pwdb-replay.csv)包含 56,862 拍。56,195 拍顺序正常，12 拍颞浅动脉的公开两峰重合且 P1in 晚于 P2pk，主动脉根部 144 号的 e 点过早。后 13 拍只用于归档对照。另有 512 拍未定位到 b 点，107 拍缺少 c 点，35 拍找不到舒张期峰。原始表也缺少这 654 拍的 AP。没有根据个体编号、部位或误差调整选择规则。

对 56,208 条有参考的记录，最大斜率、收缩峰、P1in、P1pk、P2in、P2pk **六个时间均逐点一致**，包括前次的 27 条大偏差。[MATLAB 原表核对](../validation/pwdb-replay-table.csv)中，C++ 输出对原始表的最大差为 $7.11\times10^{-15}$ mmHg 和 $1.43\times10^{-14}$ 个百分点以内。用同一组选点重新计算，以 `100 × AP / PP` 的运算顺序读得的双精度值也与 MAT 原表一致。改用已舍入的 `pwdb_pw_indices.csv`，对其 `AI` 列的平均绝对差为 0.000195 个百分点，对 `100 × AP / PP` 为 0.000262 个百分点。

## 从导出压力恢复计算输入

[模拟数据提取](https://github.com/peterhcharlton/pwdb/blob/5a0d472706b5f87fa1962fa5d1b8412f4e432315/pwdb_v0.1/extract_pwdb_simulation_data.m#L64-L75)调用 [ConvertHistoryFiles](https://github.com/peterhcharlton/pwdb/blob/5a0d472706b5f87fa1962fa5d1b8412f4e432315/pwdb_v0.1/Additional%20Functions/ConvertHistoryFiles.m#L775-L805)。[连续化函数](https://github.com/peterhcharlton/pwdb/blob/5a0d472706b5f87fa1962fa5d1b8412f4e432315/pwdb_v0.1/Additional%20Functions/ConvertHistoryFiles.m#L943-L953)把末两点外推的下一个值与首点之间的差，按线性斜坡加到原始历史上。[导出函数](https://github.com/peterhcharlton/pwdb/blob/5a0d472706b5f87fa1962fa5d1b8412f4e432315/pwdb_v0.1/export_pwdb.m#L251-L266)再除以 133.33。令 $m=N-1$，$x$ 为修正前的 Pa，$y$ 为修正后的 Pa，编号从 0 起。可直接消去原始端点。

$$
d=x_0-(2x_m-x_{m-1}),\qquad y_i=x_i+\frac{i}{m}d,\qquad
d=m(2y_m-y_{m-1}-y_0).
$$

1. 从导出值乘 133.33 获得近似 $y$。用末式估计 $d$，将修正量和去斜坡后的 $x_i$ 分别舍入至 0.01 Pa。这个步长由该批数据的数值分布提出，属于可检验的假设。
2. 按原运算顺序重新算 $d=x_0-[x_m+(x_m-x_{m-1})]$，再先乘 $i$、后除 $m$。所有 22,819,615 个样本均能在 binary64 下逐值还原原始 mmHg。仅乘 133.33 会使 879,296 个 Pa 值与该重建有末位差异。重建时若先算步长再逐点相乘，会有 18,776 个样本无法精确导回。
3. 全拍可逆提供了数值一致性的证据。不能据此断言任何设备都遵守这一量化规则，也无法证明原模拟器未舍入前的状态唯一。重建过程与误差统计分别由 [C++](../src/pwdb.cpp) 和 [NumPy](../tools/pwdb_history.py) 实现。

## 为什么末位会改变符号

[PWDB 处理脚本](https://github.com/peterhcharlton/pwdb/blob/5a0d472706b5f87fa1962fa5d1b8412f4e432315/pwdb_v0.1/pwdb_pwa.m#L501-L506)调用 PulseAnalyse10。其[单拍预处理](https://github.com/peterhcharlton/pulse-analyse/blob/4c4397e80758d5cb8e0ca34f86eac7fa01c5563e/archive/PulseAnalyse10.m#L108-L131)和[对齐操作](https://github.com/peterhcharlton/pulse-analyse/blob/4c4397e80758d5cb8e0ca34f86eac7fa01c5563e/archive/PulseAnalyse10.m#L1870-L1881)将首个最低点移到开头，再在末尾补回首点。先对这个闭合序列重复三拍，在中间拍读取[一至三阶导数](https://github.com/peterhcharlton/pulse-analyse/blob/4c4397e80758d5cb8e0ca34f86eac7fa01c5563e/archive/PulseAnalyse10.m#L758-L783)。五点中心斜率按时间顺序累加，除以 10 再乘 500，连续执行三次。需要四阶导数时在已取出的中间拍上用九点中心斜率，首尾按最近完整窗口的值补足。[极值规则](https://github.com/peterhcharlton/pulse-analyse/blob/4c4397e80758d5cb8e0ca34f86eac7fa01c5563e/archive/PulseAnalyse10.m#L1679-L1693)接受严格峰谷和恰为两点的平台，取平台首点。搜索位置使用一基样本号。

- 对 [b 点](https://github.com/peterhcharlton/pulse-analyse/blob/4c4397e80758d5cb8e0ca34f86eac7fa01c5563e/archive/PulseAnalyse10.m#L1237-L1251)要求二阶导为负且早于闭合序列的四分之一处。[e 点](https://github.com/peterhcharlton/pulse-analyse/blob/4c4397e80758d5cb8e0ca34f86eac7fa01c5563e/archive/PulseAnalyse10.m#L1182-L1216)若为首个候选且无合适拐点，改取下一峰。后续根据 [P1in 和 P2in 规则](https://github.com/peterhcharlton/pulse-analyse/blob/4c4397e80758d5cb8e0ca34f86eac7fa01c5563e/archive/PulseAnalyse10.m#L1334-L1400)与[峰位调整](https://github.com/peterhcharlton/pulse-analyse/blob/4c4397e80758d5cb8e0ca34f86eac7fa01c5563e/archive/PulseAnalyse10.m#L1096-L1127)确定交点与峰。另检查 [f 点](https://github.com/peterhcharlton/pulse-analyse/blob/4c4397e80758d5cb8e0ca34f86eac7fa01c5563e/archive/PulseAnalyse10.m#L1218-L1233)、[舒张期峰](https://github.com/peterhcharlton/pulse-analyse/blob/4c4397e80758d5cb8e0ca34f86eac7fa01c5563e/archive/PulseAnalyse10.m#L1299-L1312)及[整拍标志点有效性](https://github.com/peterhcharlton/pulse-analyse/blob/4c4397e80758d5cb8e0ca34f86eac7fa01c5563e/archive/PulseAnalyse10.m#L1147-L1158)。不把时序冲突自动改成另一对峰。
- 在相同输入上，令 $q_i=100x_i$ 为整数，整数版比较 $m q_i+i(q_0-2q_m+q_{m-1})$。正的公共因子不影响同阶导数的大小关系。三次五点与一次九点卷积的系数绝对值之和分别为 6、6、6、20。C++ 检查 $5m\max |q_i|\,6^3\,20<2^{53}$，确保乘加中的整数可用双精度精确表示。[独立实现](../tools/pwdb_extrema.py)使用有符号 64 位整数并核对溢出界。
- 腹主动脉第 2389 号的第 29、30 点一阶导数分子均为 44,362,680。浮点计算却使第 30 点约低 $1.75\times10^{-10}$ Pa/s，恰好成为局部谷。P1in 和 P2pk 因而取 30、77，增强指数为 +40.17%。整数计算中两点位于上升台阶，没有局部谷。回退后取 71、147，增强指数为 −31.77%。对这个例子，单靠恢复 Pa 也无法判断哪个拐点在生理上更恰当。

[逐项替换的全库结果](../validation/pwdb-roundoff.csv)以浮点归档为基准。每次只改变表中一项，按同一压力评价所选位置。两组计算都能定位时才比较六个时间和增强指数。

| 改动 | 两者均可算 | 可用性改变 | 至少一个点变化 | AIx 相差 >1 个百分点 | AIx 相差 >10 个百分点 |
|---|---:|---:|---:|---:|---:|
| 直接乘 133.33 得 Pa | 56,208 | 2 | 146 | 30 | 6 |
| 不补回首样本 | 56,205 | 3 | 0 | 0 | 0 |
| 循环比较后选定起点 | 56,208 | 0 | 7 | 6 | 1 |
| 以整数判定极值 | 56,147 | 61 | 1,111 | 223 | 36 |

整数对照只检查数值稳定性。归档值和对照值都保留，未用更接近参考的一项去替代另一项。

### 先前的 27 条大偏差

[逐条结果](../validation/pwdb-replay-outliers.csv)以已舍入表的 `100 × AP / PP` 为参照，列出 `--a3-archive` 相差超过 10 个百分点的 27 条记录。表中位置均为文件内从 0 起的点号。采用整数选点可重现其中 26 条的旧读数，误差小于 $10^{-9}$ 个百分点。余下一条由起点选择重现。上述两项分别单独试验，没有联合拟合。

全库 71 条记录有不止一个等高最低点。若让每一个最低点轮流作起点，按字典序选最小的循环序列，就可以消除读入顺序对这一步的影响。这样选时，7 条的标志点改变。只有胫前动脉第 3391 号的增强指数变化超过 10 个百分点。该拍共 393 点，第 0 和 392 点同为最低。按归档顺序从第 0 点开始，文件中第 89 点的一阶导数谷的一基序号为 90，满足 180 ms 的上限。从第 392 点开始，该谷的序号变为 91，因而回退到四阶导数的谷，取文件中第 51 点。第二峰均在第 127 点，增强指数从 −24.01470% 变成 −34.52489%。[离线边界样例](../examples/pwdb/replay-boundaries.csv)包含此拍。

## 两个增强压参考为何不同

`pwdb_data.mat` 中有两种取值方式。[脉搏指标表](https://github.com/peterhcharlton/pwdb/blob/5a0d472706b5f87fa1962fa5d1b8412f4e432315/pwdb_v0.1/export_pwdb.m#L721-L736)使用[最低点对齐后算出的 AP 和 AI](https://github.com/peterhcharlton/pulse-analyse/blob/4c4397e80758d5cb8e0ca34f86eac7fa01c5563e/archive/PulseAnalyse10.m#L1757-L1758)。另一张 [haemods 表](https://github.com/peterhcharlton/pwdb/blob/5a0d472706b5f87fa1962fa5d1b8412f4e432315/pwdb_v0.1/pwdb_pwa.m#L746-L789)保留对齐后的标志点编号，再在未循环移位的压力上读取数值。两张表都应保留原值。在[五个共同测点](../validation/pwdb-replay-clocks.csv)的 21,861 条有效记录中，346 条的第一最低点偏离首样本。这 346 条的两种增强压相差都大于 0.011 mmHg，23 条异号，均位于颈动脉。分别使用相应坐标，第二张表的 AP 和 AI 也可逐值核对。

例如颈动脉第 455 号有 475 个样本，第一最低点位于第 465 点。公开的 52 和 146 是对齐后的编号，用它们直接读取文件可得 −13.457 mmHg。先加 465 再取模得到文件中的 42 和 136，差为 +6.7924 mmHg。两个例子展示的是坐标和计算精度的影响，均无独立的临床真值。

## 重现

从项目根目录运行。离线测试只需构建 C++ 和 Python，`--scipy` 另做独立计算。全库需 NumPy、SciPy、[Zenodo 3275625](https://zenodo.org/records/3275625) 中的 `pwdb_data.mat` 和 `pwdb_pw_indices.csv`，两份输入都校验 SHA-256。复算目录应当不存在。图形另需 Matplotlib 和中文字体。

```sh
ctest --test-dir build -R 'pwdb_history|pwdb_landmarks|pwdb_transit' --output-on-failure
python3 tests/pwdb_landmarks.py build/eon-pwdb --scipy
python3 tools/validate_pwdb_replay.py build/eon-pwdb "$DATA" build/replay --check
python3 tools/validate_pwdb_rounding.py "$DATA" build/replay/records.csv build/roundoff --check
python3 tools/plot_pwdb_replay.py validation build/replay.svg
```

[主验证](../tools/validate_pwdb_replay.py)保存逐条 `records.csv`，六个索引是对齐后从 0 起的点号，`origin` 指向文件的最低点。`clocks.csv` 另列两种 AP 和 AI。[数值对照](../tools/validate_pwdb_rounding.py)独立重算所有六点与可用性，再替换单个计算步骤。两者产出的明细均写在构建目录。

若装有 MATLAB，可直接读取原生 table 类型做[未舍入对照](../tools/check_pwdb_table.m)。本次复算使用 R2024a。以下命令从 MATLAB 的项目工作目录执行，`DATA` 指向同一份通过校验的文件目录。

```matlab
addpath('tools')
check_pwdb_table(getenv('DATA'), fullfile('build','replay'))
```

[C++ 接口](../include/eonwave/pwdb.hpp) · [样例说明](../examples/pwdb/README.md) · [波足时差的独立复算](pwdb-transit.md) · [数据许可 PDDL 1.0](https://opendatacommons.org/licenses/pddl/1-0/)
