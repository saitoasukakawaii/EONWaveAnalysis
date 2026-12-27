# 0.3 批量压力分析与波事件

[全精度 P/U/A 批处理](pwdb-speed.md)使用独立的 `eon-pwdb --pua` 接口，保留测点的原始裁剪时间与点数。下述纯压力命令维持原来的输入格式。

对有共同时间轴的多拍成对压力，可使用 [`eon-wave --pressure-pairs`](tbadflow.md)。该模式按给定周期计算相位平均和连续压差界。

对 PWDB 单拍，[表 A3 的独立实现与参考时钟核查](pwdb-landmarks.md)区分初始拐点和第一峰。`eon-pwdb --a3` 追加独立的 `a3_*` 字段，`--a3-archive` 采用作者归档的早期拐点回退约定。默认列和原来的两种增强压均保留。

## 单条压力波形与全库运行

`eon::wave::analyze_pressure(p, dt, smooth, shoulder_window_s)` 接收单个等间隔半开周期。压力用 Pa，时间用秒。该接口与 `analyze_beat` 共享压力统计和标志点识别，仅压力输入时不推断速度、特征阻抗或波强。

`eon-pwdb` 从标准输入按行读取 PWDB v0.2.0 的单个 **P 文件**，固定 500 Hz，输入和输出压力单位均为 mmHg。它将输入按原导出系数 133.33 转成 Pa 后调用上述接口，保留每条记录的有效长度。表头为 Subject Number 和连续的 pt1、pt2 等列。拒绝重复编号、内部缺失、列数不一致、非有限样本和不足 16 点的周期。允许行尾 NaN 或空值填充。若退出码非零，应丢弃该次已写出的部分结果。

```sh
./build/eon-pwdb --shoulder-ms 32 < PWs_AorticRoot_P.csv > aorta.csv
python3 tools/pwdb_cohort.py ./build/eon-pwdb /path/to/pwdb cohort-results
```

第二条命令需要 [Zenodo 3275625](https://zenodo.org/records/3275625) 原始的 `PWs_csv.zip`、`pwdb_pw_indices.csv`、`pwdb_onset_times.csv`。输出目录须是新路径。每次读取一个测点文件，按受试者编号匹配参考行。全库检查限定 4,374 个编号和 13 个测点，并核对每个年龄组各 729 人。输出包括逐人逐点的 `measurements.csv`、按测点汇总的 `summary.json` 和误差超限记录 `violations.csv`。GitHub 工作流在运行前核验三个文件的校验值，将这些结果保留 30 天。

**验收范围**仅包含 SBP、DBP、MBP 和 PP，逐项容差 0.05 mmHg，任何一项超限、缺失或非有限均失败。波足、增强指数和波事件另行评估。PWDB 是模拟人群，不能据此推断临床诊断准确性。

## 肩峰与切线波足

`eon-wave --beat` 和 `eon-pwdb` 的附加参数 `--shoulder-ms 32` 启用探索性识别。默认关闭，全库脚本默认启用 32 ms。对周期压力作对称二次 Savitzky–Golay 局部拟合，窗口点数为 $2\operatorname{round}(W/(2\Delta t))+1$，W 以秒计，最少 5 点，最多四分之一周期。500 Hz 下 32 ms 对应 17 点。中心对称滤波不平移时间轴。该滤波仅用于找候选，压力取输入压力序列在候选时刻的值。若同时使用 `--smooth`，输入序列已经过三点滤波。

| candidate_method | 计算条件 |
|---|---|
| disabled | 未启用 |
| two_peaks | 直接保留严格双峰法的结果 |
| sg_pair | 主峰以外有一个满足间距、谷深要求的局部最大值 |
| sg_early_shoulder | 主峰前出现唯一可信的减速后再升压拐点 |
| ambiguous / unresolved | 多解或证据不足，候选值留空 |

搜索区间从切线波足后 5.5% 到 35% 周期，有切迹时提前半个滤波窗终止。拟合压力须高于舒张压加 55% PP，与主峰间距至少为 4% 周期和一个窗口跨度中的较大值。局部双峰要求谷深达到 1% PP。早期肩峰要求拟合曲率由负转正、局部上升速度在全局最大值的 0 到 35% 之间、后续斜率再增加超过全局最大值的 6%，且距离最高拟合压力至少 2% PP。这些阈值仅为可复核的工程设定。该方法未覆盖所有外周晚期肩峰。

原来的 `aix_ratio` 仍只采用严格双峰。候选比值单列为 `candidate_aix_ratio`，与原始参考表的 AP/PP 比较时，误差按百分点统计。仅统计两边都可计算的记录，同时给出覆盖数，禁止将未识别结果填零。原始参考与此处的 P1、P2 定位算法有差异，尤其在外周波形中。参考算法的区分见 [VascAgeNet 综述](https://doi.org/10.1152/ajpheart.00705.2022)。

`foot_method=max_slope` 表示最大斜率切线法。若切线波足至主峰的循环间隔低于周期的 2.5% 或超过 50%，改从最低压开始、首次升至 70% PP 前的区间重新选取最大正斜率，标记 `initial_rise`。重试仍不满足条件时记为 `unresolved`。原始全周期最大升压速率始终单独保留。该保护是根据本次回归发现的异常增加的，需要在其他数据源复核。

对高采样率，半窗超过 32 点时按样本平移更新压力的零、一、二次矩，每隔半窗重算一次以限制舍入累积。拟合中心值和二次项与[直接正规方程](../tests/pulse.cpp)对照。判峰时从最高点向两侧各扫描一次，沿途更新最低压力及后续最大升压量。固定物理窗口下总运算量与样本数成正比。原 500 Hz、32 ms 算例仍逐点直接求和。

每个测点的波足均以原始本地周期计时。恢复相对根部的延迟时，将两地起始时间差与本地波足时间差相加，并按根部周期取最短时间差。官方 PTT 和起始时间表共享数据源，见 [PWDB 导出程序](https://github.com/peterhcharlton/pwdb/blob/5a0d472706b5f87fa1962fa5d1b8412f4e432315/pwdb_v0.1/export_pwdb.m)。该对照反映时间原点和波足定义的差异，不能独立验证 PWV。

## FCW、FEW、BCW 和 BEW

```sh
python3 examples/pulse.py > build/pulse.csv
./build/eon-wave examples/tree.csv build/pulse.csv event-results --beat --events 0.01 --shoulder-ms 32
```

`--events` 接受 (0,1] 内的比例。示例使用该测点两个方向绝对波强峰值中较大者的 1%。按 [P–U 分离](pulse.md) 的方向压力增量识别事件。每个方向独立分段，可以同时存在正向和反向波。低于阈值、压力增量为零或换号时结束一段。

| 事件 | 方向 | 方向压力增量 | 波强符号 |
|---|---|---|---|
| FCW | 前向压缩 | 正 | 正 |
| FEW | 前向膨胀 | 负 | 正 |
| BCW | 后向压缩 | 正 | 负 |
| BEW | 后向膨胀 | 负 | 负 |

`events.csv` 提供起止相位、峰值时刻、时长、区间数、累计方向压差、带符号的归一化波强峰值和时间积分。每个区间的 $WI^\pm=\pm(dP^\pm)^2/(\rho c\Delta t^2)$，积分为 $\sum WI^\pm\Delta t$，单位 W/(m²·s)。峰值记录在区间右端，跨零相位的单个事件标记 `wraps=1`，持续时间按完整区间数计。积分不能解读为水力能量。事件数量和积分随滤波、噪声、采样率、波速与阈值变化，不能直接归因到某个器官或反射点。相关背景见 [压力流量波分析综述](https://pmc.ncbi.nlm.nih.gov/articles/PMC7481457/)。
