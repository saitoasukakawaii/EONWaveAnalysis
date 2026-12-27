# PWDB 的收缩期标志点、增强压与导出时钟

**复算公开数据库时，优先保留双精度波形，同时报告无法定位的比例和大误差。** 在 PWDB 的 56,208 条有效参考上，双精度加归档回退可以比较 56,195 条。增强指数的平均绝对差为 0.0233 个百分点，最大绝对差仍达 71.94 个百分点。个别记录甚至会给出相反的增强压符号。

后续[按原始采样顺序恢复 Pa 并重走单拍流程](pwdb-replay.md)已逐点复现这 56,208 条记录的六个标志点。将浮点判定改为精确的整数比较后，又有 36 条增强指数相差超过 10 个百分点。下文保留常规算法与回退规则的原对照，便于区分归档复现与数值稳定性。

![相同记录上的标志点规则、输入精度与两种错误实例](../validation/pwdb.svg)

[数据](https://zenodo.org/records/3275625)由数值模型生成，含 4,374 名虚拟受试者的 13 个测点。本文的每条记录指一人一处的一拍，同一人的多个测点有相关性。这里衡量的是对作者算法输出的复现程度。结果不能推断临床准确度，也不能把负增强压解释为负的反射压力。相关物理解释见 [VascAgeNet 综述](https://doi.org/10.1152/ajpheart.00705.2022)。

## 直接试用

```sh
# 90 个病例的公开十进制读数和相同记录的双精度读数
./build/eon-pwdb --a3 --shoulder-ms 32 < examples/pwdb/PWs_fixture_P.csv > build/table.csv
./build/eon-pwdb --a3-archive < examples/pwdb/PWs_precise_P.csv > build/archive.csv

# 全精度单测点，不解包到磁盘。此适配器需要 NumPy 和 SciPy。
python3 tools/pwdb_mat.py /path/to/PWs_mat.zip Carotid | ./build/eon-pwdb --a3-archive > build/carotid.csv
```

[样本编号与参考值](../examples/pwdb/cases.csv)与[提取说明](../examples/pwdb/README.md)。`eon-pwdb` 读一拍 500 Hz 等间隔压力，末端不重复首样本。表中压力为 mmHg，时间单位为秒，自输入首行的 pt1 起算，pt1 对应 0。尾部 NaN 填充不参与计算。选项互斥，均可与 `--shoulder-ms` 合用。省略表 A3 选项时不新增列。任一管道步骤非零退出时应丢弃该轮输出。

[C++ 接口](../include/eonwave/pulse.hpp) `pwdb_landmarks(p, options)` 接收 Pa，`ap_pa` 为 Pa，`aix` 为无量纲比值。`PwdbOptions` 可独立指定过滤器和早期拐点规则。命令行追加以下字段。

| 字段 | 用法 |
|---|---|
| `a3_status` | 仅 `resolved` 可读取 AP 和 AIx。其余行保留已找到的中间点 |
| `a3_filter`、`a3_cutoff_hz` | 输入路径与合成响应的半功率频率。`raw` 时频率为空 |
| `a3_p1_fallback`、`a3_p1_method` | 配置的回退规则与实际使用的导数。`last_d1` 或 `last_d4` 表示第二次回退 |
| `a3_origin_s`、`a3_peak_s`、`a3_ms_s` | 分析起点、分析波形最高点、最大升压斜率时刻 |
| `a3_a_s` 至 `a3_e_s` | 表 A3 的导数标志点。e 不能直接等同于实测瓣膜关闭时刻 |
| `a3_p1in_s`、`a3_p1pk_s`、`a3_p2in_s`、`a3_p2pk_s` | 前后两组拐点及峰值候选，回写到原始时钟 |
| `a3_ap_mmhg`、`a3_aix_ratio` | 在原始压力读取 `P(P2pk) − P(P1in)`，再除以原始极差 PP。乘 100 后用百分数表示 |

**留空条件**包括平坦波、完全重复的子周期、时长不够覆盖 180 ms 的搜索边界、升压顺序异常、找不到必需的导数极值或峰序冲突。按实际输出区分 `flat`、`repeated_cycle`、`short_cycle`、`rise_order`、`no_a`、`no_b`、`no_p1in`、`no_e`、`no_c`、`no_p2in`、`pair_order`。输入本身不足 16 点、含非有限值或非法频率时拒绝整次运行。缺失不填零。

## 哪个压力差在比较

[Charlton 等（2019），表 A3](https://pmc.ncbi.nlm.nih.gov/articles/PMC6879924/)区分 P1in 和 P1pk。[作者归档的增强压定义](https://github.com/peterhcharlton/pulse-analyse/blob/4c4397e80758d5cb8e0ca34f86eac7fa01c5563e/archive/PulseAnalyse10.m#L1757-L1758)用第二峰减早期拐点。项目的[严格双峰法](pulse.md)取第二峰减第一峰，[肩峰候选](cohort.md)另外容许早期肩峰。三组比值保留各自的列。主参照始终用原始表中 `100 × AP / PP`，不从标志点倒推后替换它。预测值使用各自输入的 PP。误差均为预测减参考，以百分点计。

- [更换参照](../validation/pwdb-targets.csv)而保持预测和样本完全相同，严格双峰的 5,394 条记录对原 AP/PP 的平均绝对差为 11.67，对作者两个峰高差除以 PP 为 5.72。两种参照有 2,306 条异号。肩峰候选的 12,436 条记录对应 13.40 和 8.27。
- [更换预测](../validation/pwdb-a3-common.csv)而保持 AP/PP 和样本完全相同，5,394 条严格双峰可比记录的平均绝对差从 11.67 到表 A3 的 2.54、归档回退的 1.08。12,435 条肩峰候选可比记录上分别为 13.39、1.50、0.76。这两组样本有选择性，不能用它们的均值代替全库误差。

## 标志点与导数的四种规则

[论文附表](https://api.repository.cam.ac.uk/server/api/core/bitstreams/5f1dd5cd-87f8-412f-ba1e-473b373c2fe5/content#page=18)给出搜索窗。[PWDB 生成脚本](https://github.com/peterhcharlton/pwdb/blob/5a0d472706b5f87fa1962fa5d1b8412f4e432315/pwdb_v0.1/pwdb_pwa.m#L501-L506)调用 PulseAnalyse10。[作者归档的单拍处理](https://github.com/peterhcharlton/pulse-analyse/blob/4c4397e80758d5cb8e0ca34f86eac7fa01c5563e/archive/PulseAnalyse10.m#L110-L125)保留了两路信号，[前三级导数](https://github.com/peterhcharlton/pulse-analyse/blob/4c4397e80758d5cb8e0ca34f86eac7fa01c5563e/archive/PulseAnalyse10.m#L760-L770)来自未低通的压力。表 A3 在 P1in 过晚时写为三阶导数的谷，[归档的回退](https://github.com/peterhcharlton/pulse-analyse/blob/4c4397e80758d5cb8e0ca34f86eac7fa01c5563e/archive/PulseAnalyse10.m#L1343-L1369)涉及四阶导数。下面是从公开定义独立实现的[对照算法](../src/fiducials.cpp)。与作者原程序在边界、标志点保护、舍入等处可能不同。归档选项只指 P1in 的约定，不声称完整复刻作者软件。

1. 循环排列后将压力去最低值并按 PP 缩放。以五点二次 Savitzky–Golay 中心斜率连续求一至三阶导数，需要四阶时对第三阶导数取九点中心斜率。间隔常数不影响极值位置。平台在核实另一侧确有反转后取第一点。归一化后导数比较中的 64 倍双精度机器精度用于合并舍入量级差异。
2. 在上升段寻找最大斜率 ms，两侧的二阶导数局部峰 a 和谷 b 分别考虑 5 ms 初始缓冲与全周期前 25% 的上界。P1in 取 100 ms 界限之后的首个一阶谷和 b 后第二个一阶谷中较早者。若 b 后只有一个谷，第二候选就用该谷。只有后一候选受 b 的限制。要求最终 P1in 晚于 ms。
3. 若候选超过 180 ms 界限，按下表回退。表中的 k 为从分析起点数起的零基样本号。`d4_index` 和 `archive` 使用样本号加一与界限比较，输出时刻仍为原始的零基时刻。边界假设在查看误差后提出，四种结果并列保留。
4. 用 ms 至 60% 周期内的二阶峰查找 e，按表 A3 排除可能误认的 c。再在 b 和 e 之间寻找 c、d。无二阶峰时 c 可取三阶谷，无合适二阶谷时 d 与 c 重合。P2in 从 d 前最后一个三阶谷起选，必要时扩至 e，再查找后续压力峰。把较靠近收缩峰的候选移到该峰，两侧在分界中点之前或之后分别取更高的局部峰。若 P1pk 或 P1in 不早于 P2pk 则拒绝给出比值。

| CLI | 汇总表方法 | 第一次回退 | 仍过晚时 |
|---|---|---|---|
| `--a3` | raw | k > 50 的首个三阶谷 | k < 90 的最后一个一阶谷 |
| `--a3-d4` | d4 | k > 50 的首个四阶谷 | k < 90 的最后一个一阶谷 |
| `--a3-d4-index` | indexed | k ≥ 50 的首个四阶谷 | k < 89 的最后一个一阶谷 |
| `--a3-archive` | archive | 优先 50 ≤ k < 90 的首个四阶谷 | 此窗内没有候选时取 k < 50 的最后一个四阶谷 |

前两行在 k > 90 时触发回退，后两行在 k ≥ 90 时触发。第二、三行用来分开检查导数阶次、编号界限、最终回退的影响。正文规则中第一步回退找不到任何谷时留空。

## 怎样读结果

### 同一批记录的两种精度与四种回退

[共同样本表](../validation/pwdb-rules.csv)限定八种组合同时可算的 **55,439** 条记录，按条等权。右列给出绝对差超过 10 个百分点的条数，这个界限仅用于展示分布尾部。P95 按绝对差从小到大选取第 ⌈0.95 n⌉ 项。

| 回退 | CSV 平均绝对差 | MAT 平均绝对差 | MAT P95 | CSV 超过 10 | MAT 超过 10 |
|---|---:|---:|---:|---:|---:|
| 表 A3 三阶 | 2.0582 | 1.5839 | 7.3618 | 2,150 | 1,587 |
| 改用四阶 | 1.4589 | 0.2836 | 0.2352 | 1,650 | 571 |
| 加一基编号 | 1.3777 | 0.0361 | 0.00104 | 1,470 | 35 |
| 加归档末次回退 | 1.3745 | 0.0233 | 0.00101 | 1,469 | 27 |

[CSV 全部结果](../validation/pwdb-a3.csv)和[MAT 全部结果](../validation/pwdb-mat.csv)按各自可算记录统计。双精度归档回退中，32,449 条采用一阶谷，23,209 条采用窗内四阶谷，537 条采用前一个四阶谷。13 条有参考但无法定位，分别是 12 条峰序冲突和 1 条 e 点不可靠。另有 654 条缺少 AP 参考，其中归档回退仍给出 35 个预测，它们不参加误差统计。各类失败明细见 [MAT](../validation/pwdb-mat-status.csv) 和 [CSV](../validation/pwdb-a3-status.csv)。

[精度对照](../validation/pwdb-precision.csv)按同一方法在两种格式都可算的样本统计。归档回退有 56,192 条，两格式预测相差超过 10 个百分点的有 1,593 条。CSV 量化可以微移压力极值、改变导数极值数目，进而切换回退路径。[按年龄组的 CSV 结果](../validation/pwdb-a3-age.csv)中，25 岁组归档回退的平均绝对差为 2.21，75 岁组为 0.96。组间可计算比例、波形与模型条件也有差异，不能作年龄因果解释。

**反例**见[逐测点最大偏差](../validation/pwdb-extremes.csv)。腹主动脉 2389 号的双精度波形有 338 点。作者的 P1in、P2pk 为零基第 30、77 点，参考为 +40.17%。归档回退选中第 71、147 点，得到 −31.77%。参考峰序倒置的颞浅动脉 118 号则返回 `pair_order`。这些反例保留在[离线回归](../tests/pwdb_landmarks.py)中，未针对编号或部位修改选点。

### 低通敏感性

论文报告 16.75 Hz 低通、去趋势、上升支对齐。这里在一个半开周期上按周期边界处理，无额外首尾线性校正。滤波时先用未滤波压力确定唯一的循环读法，滤波后以新最低点起算，再用相同的三阶回退规则判断极值。两类滤波器供敏感性检验。

- `--a3-kaiser` 采用[归档中的 15–20 Hz 过渡带及偏差设置](https://github.com/peterhcharlton/pulse-analyse/blob/4c4397e80758d5cb8e0ca34f86eac7fa01c5563e/archive/PulseAnalyse10.m#L236-L244)，按 [Kaiser 阶数估计](https://www.mathworks.com/help/signal/ref/kaiserord.html)构造 225 点对称 FIR。窗参数 3.395321，直流增益归一化。在周期上卷积两次，合成幅频响应为单次模的平方，数值半功率频率 16.20007 Hz。它与文中标称频率及有限重复信号的端点处理有差别。
- `--a3-butterworth HZ` 使用连续四阶 Butterworth 幅值 $1/\sqrt{1+(f/f_c)^8}$，$0<f_c<250$ Hz。按周期傅里叶系数作零相位低通，偶数点周期省略 Nyquist 项。

[共同 47,536 条记录](../validation/pwdb-a3-common.csv)上的平均绝对差分别为原始 2.05、Kaiser 6.81、Butterworth 12 / 16.75 / 22 Hz 下的 7.47 / 5.23 / 3.88 个百分点。不同路径的可比数从 48,678 到 56,185 不等。这里的已量化无噪声模拟输入不能决定实测波形该选哪个滤波器。

### 为什么同一条参考的 AP 会对不上

[作者导出程序](https://github.com/peterhcharlton/pwdb/blob/5a0d472706b5f87fa1962fa5d1b8412f4e432315/pwdb_v0.1/export_pwdb.m#L1152-L1184)按样本定位标志点压力，AP 等指标[另行写入](https://github.com/peterhcharlton/pwdb/blob/5a0d472706b5f87fa1962fa5d1b8412f4e432315/pwdb_v0.1/export_pwdb.m#L721-L736)。[CSV 标签审核](../validation/pwdb-labels.csv)逐条核实，按公布时刻读取的 P1in、P1pk、P2pk 和 Psys 压力均能从 CSV 取回。但 `P2pk_V − P1in_V` 与 AP 在 1,026 条上相差超过 0.011 mmHg，其中 39 条异号。阈值考虑两个五位有效数字压力各最多 0.005 mmHg、AP 最多 0.0005 mmHg 的舍入余量。

[全精度核对](../validation/pwdb-clock.csv)用 22,819,615 个样本核实 MAT 与 CSV 的对应顺序、长度及逐点舍入界。两者第一最低点在 200 条记录上不同。归档的[单拍对齐](https://github.com/peterhcharlton/pulse-analyse/blob/4c4397e80758d5cb8e0ca34f86eac7fa01c5563e/archive/PulseAnalyse10.m#L1870-L1881)提示了一个可检验的坐标变换。对每条波形，给两个原始索引同时加上第一最低点的零基位置并按本拍长度取模。用双精度压力读值，按 0.0005 mmHg 的 AP 舍入界统计。

| 两个时刻的处理 | 超界条数 | 最大绝对差，mmHg |
|---|---:|---:|
| 直接按公布时间 | 1,026 | 20.2490 |
| 加 CSV 的最低点位置 | 104 | 2.3720 |
| 加 MAT 的最低点位置 | 0 | 0.00049995 |

颈动脉 455 号有 475 个点。直接在 MAT 第 52 和 146 点读取得 −13.457 mmHg。第一最低点在第 465 点，相当于循环前移 10 点，即 20 ms。换算后第 42、136 点给出 +6.79241 mmHg，原 AP 为 +6.7924 mmHg。该坐标检验完全由波形确定，无须按误差搜移位。较早尝试的 ±12 点共同平移计数保留在标签表，仅作探索记录。以上换算均未用于修改 AP/PP 参照、主评分时刻或预测。`pwdb-precision.csv` 中 `mat_timing_both_after_min` 单独列出换算后两点均命中的数量。

### 循环起点

[旧版](../validation/pwdb-origin-baseline.csv)在文件起点变动时，等高峰及相等中心差分的第一次命中可能改变。逐条选择首个最高点后、首个最大斜率后、半个周期处作为新起点，移位次数共 170,586 次。原有 29,015 条不同记录至少一次发生变化，变化比较共 29,355 次，其中峰时刻 28,651 次，波足 704 次。基线按测点的 `any_cut` 统计去重数。

[修订后](../validation/pwdb-origin.csv)每个回退选项分别做以上三次移位，四种规则共 682,344 次。映回原始周期后，标志点时刻、缺失状态、分类和增强指数均无超限差异。时刻按最短循环差、容差 $10^{-10}$ s 比较，比值和 A3 的 AP 容差为 $10^{-10}$，四项压力统计的容差为 $10^{-9}$ mmHg。基于[最小循环表示](https://research.ibm.com/publications/fast-canonization-of-circular-strings)选取固定读法，只用于内部定位。对完全重复的非恒定子周期，拒绝给出唯一的时刻。[测试](../tests/pulse.cpp)还穷举全部 65,534 个非常数的 16 点二值周期。

## 复算

[Zenodo 3275625](https://zenodo.org/records/3275625) 的 PDDL 1.0 数据放到 `DATA` 目录。CSV 核查使用 `PWs_csv.zip`、`pwdb_pw_indices.csv`，精度核查另需 `PWs_mat.zip`。原[全库压力验收](cohort.md)还需要 `pwdb_onset_times.csv`。原始压缩包不随源码分发。脚本校验输入指纹，各次运行使用新的输出目录。全量复算使用 Python 3、NumPy 和 SciPy，绘图另需 Matplotlib 及中文字体。

```sh
python3 tests/pwdb_landmarks.py ./build/eon-pwdb --scipy
python3 tools/audit_pwdb.py ./build/eon-pwdb "$DATA" build/origin --check
python3 tools/validate_pwdb_landmarks.py ./build/eon-pwdb "$DATA" build/fiducials --check
python3 tools/validate_pwdb_precision.py ./build/eon-pwdb "$DATA" build/precision --check
python3 tools/plot_pwdb.py validation build/pwdb.svg
```

`audit_pwdb.py` 可另加 `--baseline OLD_EON_PWDB`，用 0.21.0 原始程序复算旧版表。`build/precision/reference-clock.csv` 含每条有效参考的两套时刻、两种最低点及 AP 对照。表中索引以 0 为起点。原始标签、主对照、诊断字段分别保留。`--check` 检查版本内的数值回归，不能证明模型无偏。
