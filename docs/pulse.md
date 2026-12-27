# 单周期分析与 PWDB 数据导入

## 输入约定

`--beat` 表示选中的记录恰好是一个等间隔心动周期，末端不重复首样本。以 500 Hz、1 s 为例，时间为 0 到 0.998 s，共 500 点。若有多条周期编号，必须通过 `--cycle N` 选择一条。无编号时由调用者保证单周期条件。程序不对连续记录自动分搏。最少 16 点仅为计算下限，不能保证切迹等形态可辨。所有测点必须有共同的时间原点。

```sh
python3 examples/pulse.py > build/pulse.csv
./build/eon-wave examples/tree.csv build/pulse.csv beat-results --cycle 1 --beat
```

打开 `beat-results/report.md` 或 `pulse.svg` 可以检查波足、压力峰、切迹候选及 P–U 环。绿色点表示切线与舒张压的交点，可能位于压力曲线下方。示例采用合成波形，根部 PP 为 4000 Pa、AP 为 800 Pa、AIx 为 0.2。远端延迟 0.1 s，路径长 0.5 m，预计路径波速为 5 m/s。

可用 C++ 接口 [analyze_beat 和 transit](../include/eonwave/pulse.hpp) 直接分析同步压力与速度。原始 P、U、采样间隔、密度和指定局部波速依次以 Pa、m/s、s、kg/m³ 和 m/s 输入。所有单周期时刻均相对本周期第一行。原有 `waves.csv` 的时间仍用输入绝对时间。

## 压力特征与质量标记

各周期先从最低压力开始分析。最低值并列时，按字典序选择最小的完整循环读法。峰、切线和候选搜索共用该起点，所有结果再映回输入的半开时间轴。若非恒定信号由完全相同的子周期重复组成，就没有唯一的定位，形态记作 `repeated_cycle`，保留压力统计。详见[全库循环移位、双峰与拐点对照](pwdb-landmarks.md)。循环选点的背景见 [Shiloach（1981）](https://research.ibm.com/publications/fast-canonization-of-circular-strings)。

`pulse.csv` 按测点输出收缩压与舒张压（周期最大和最小值）、平均压（等间隔周期均值）、脉压 PP（最大减最小）、心率和最大压力上升速率。默认以周期中心差分的最大正斜率过该点作切线，与舒张压水平线的交点为波足。最大压力点作为主峰。主峰间隔异常时会重试初始升压段的切线，详见 [保护条件和可选肩峰方法](cohort.md)。

以下为本项目为明确双峰波形选取的可复核规则，未照搬 PulseAnalyse 的全部标志点算法。阈值是工程选择，未经人群标定。

- 寻找主峰后、波足起算周期的 20% 至 55% 内的局部低谷。要求后续 18% 周期内出现局部峰，回升至少为 PP 的 2%，且次峰低于最高压至少 5% PP。仅唯一候选输出切迹时间。切迹与真实瓣膜关闭时刻可能不同。
- 从最大上升斜率到切迹之间须正好有两个峰，间隔至少为周期的 3.5%，两峰间的谷比两峰中较低者至少低 2% PP。按先后顺序得 P1、P2。增强压 AP = P2 − P1，AIx = AP / PP。结果为比值，0.2 对应 20%，允许负值。
- `two_peaks` 表示满足上述条件。`flat_or_unresolved`、`inconsistent_upstroke`、`unresolved_notch`、`ambiguous_notch`、`unresolved_systolic_pair` 分别表示平坦或无法解析、上升支与主峰顺序不可靠、切迹缺失、切迹多解、收缩双峰未分辨。肩峰未分辨时 AP、AIx 留空。噪声、失真和周期截断均可能造成误判。

## P–U 分离与局部波速

当瞬时面积来自平方根弹性管壁模型时，使用 [`--nonlinear`](nonlinear.md) 可并列查看瞬时波速、压力和流量分离、波强及波事件。

`local_speed.csv` 汇总 PU 环及平方和法结果。提供瞬时面积后还可比较 lnDU、QA 和 D²P。详见[拟合区间、方向波强比与 55 段模型验证](local-speed.md)。

若输入包含 `<id>_mid_area`（m²），速度取每一时刻的 Q/A(t)，否则用参考面积。若启用 `--smooth`，对原始 P 和算好的 U 各滤波一次。速度来源逐测点写入报告。局部波速估计用于核对模型参数，分离仍使用拓扑中声明的 c。

- PU 环法在包含最大上升斜率的连续上升段中，取超过舒张压 10% 至 50% PP 的样点，拟合带截距的 P 对 U 直线，斜率除以密度得到局部波速。每侧搜索不超过四分之一周期。至少 4 点、正斜率及 R² ≥ 0.98 才输出估计，同时报告点数与可计算的 R²。此法要求早期反射弱且通道同步，高 R² 本身不能证明无反射。
- 平方和法用全周期增量计算 $c=\sqrt{\sum dP^2/\sum dU^2}/\rho$。对通道噪声、前后向波相关性和周期拼接敏感。
- `velocity_waves.csv` 按 $dP^\pm=(dP\pm\rho c~dU)/2$ 分离，给出净增量波强 $dP~dU$ 和方向增量波强 $\pm(dP^\pm)^2/(\rho c)$，单位 W/m²。首行使用上周期末点至当前首点的差。原有 `waves.csv` 使用定面积 P–Q 分离且首行增量为零，归一化波强额外除以时间步长平方。面积随时间变化时两条路线的差异包含面积变化的贡献。

## 两点间的时延和波速

如果两个测点各自裁剪单拍，且已知相对同一时钟的起点，用 [`foot_transit` 或 `eon-pwdb --paths`](pwdb-paths.md) 可以处理不等拍长。以下 `--beat` 的两条压力记录要求时间逐点同步。

`transit.csv` 默认从最近的已测祖先到下游，距离由路径长度求和。对不同分支可用 `--pair Carotid Femoral 0.52` 追加自定义有效距离（示例值，单位 m），可重复指定。距离应按研究所用的测量定义提供。程序不会把两条支路长度之和自动作为有效距离。

波足法计算下游与上游波足之差。整周期法对去均值压力作循环归一化互相关，相关峰邻域采用三点抛物线插值。FFT 在原始采样网格上检查全部时延。点数不是 2 的幂时，先补零计算线性互相关，再按原周期折回负时延部分。与最高点不相邻且相关系数相差不超过 10⁻¹⁰ 的其他局部极大值会触发歧义标记。此时只报告离散峰值，相关时延及其波速留空。脉压放大比为下游 PP 除以上游 PP。

[长记录回归](../tests/pulse.cpp)使用一个周期内三段完全相同的脉冲。采样率为 3000 Hz、预设循环平移 50 ms、有效距离 0.25 m 时，旧版的 2048 点粗定位使等高峰错开，返回 383.33 ms 和 0.652 m/s。完整网格保留了三个同高峰，在 1500、3000、3072、9000、12000 点的测试中都标记为多解。这里的歧义判据只约束互相关，波足法另行计算。

对已选定的相关峰，插值斜率和曲率直接用两条压力波形的循环差分内积计算，避免三个接近 1 的相关系数相减损失精度。时序上界与半周期的等值判断留出 32 倍双精度机器精度乘以周期的舍入余量。回归还覆盖一拍 1,048,576 个采样点的单峰正弦波，防止把宽峰附近的普通采样点误判为其他峰。

两种方法都保留带符号的最短循环时延。实际传播时间应短于半个周期。负时延、小于一个采样间隔或不超过给定通道时序误差上界的时延不换算为波速。低相关、形态畸变和反射可能导致两法差异，两点间的路径平均波速不能代替局部波速。[PWV 测量综述](https://pmc.ncbi.nlm.nih.gov/articles/PMC3996237/)讨论了流量波的波足和互相关时延及其采样限制。这里比较的是压力波，循环边界和多解阈值为项目选择。

## PWDB v0.2.0 示例

从 [Zenodo 3275625](https://zenodo.org/records/3275625) 下载 `PWs_csv.zip` 和 `pwdb_onset_times.csv`。如需核对压力指标，再下载 `pwdb_pw_indices.csv`。无需解压或安装第三方 Python 库。

```sh
python3 tools/pwdb.py PWs_csv.zip 1 build/subject1.csv AorticRoot IliacBif --onsets pwdb_onset_times.csv --resample-sites
./build/eon-wave examples/pwdb_tree.csv build/subject1.csv subject1 --beat
python3 tests/pwdb_reference.py build/eon-wave .
```

转换器按 Subject Number 提取 P、U 和 A，去掉末尾的空值或 NaN 填充，拒绝内部缺失、非正面积和同一测点的 P/U/A 长度差异。按原始导出系数将压力乘 133.33 恢复为 Pa，流量由 m/s 与 m² 相乘得到。采样率固定为该版本 CSV 的 500 Hz。按各通道相对主动脉根部的起始时间向右循环移位，偏离整数采样格超过 0.01 个样本即报错。多测点必须提供起始时间表。单站点省略时保留局部周期起点。

不同测点的周期长度不一致时，默认拒绝合并。确认它们表示同一受试者的同一心动周期后，可用 `--resample-sites` 先按周期相位线性插值到首个测点的样本数，再恢复物理起始时间。与信号同目录的 `<output>.json` 记录每个测点的原始长度、输出长度、插值方法和通道平移量。该处理可能改变高频幅值和时延，不能用于推断不同心动周期之间的真实时间关系。

示例拓扑中的管径、波速和距离为演示参数。研究时请按个体几何、模型或测量数据替换。外部回归脚本选取 1、730、1459、2188、2917、3646、4374 号虚拟受试者，核对年龄覆盖 25 到 75 岁全部六组，在主动脉根部和髂分叉处分别核对 SBP、DBP、MBP、PP，共 56 项。压力基准逐测点使用原始样本，不使用插值结果。双测点转换和联合运行单独检查。允许绝对误差 0.05 mmHg，覆盖两个 CSV 各自的取整。该验证范围不含切迹、AIx、波速、波强或临床准确性。

## 依据

- Charlton 等，[Pulse Wave Database](https://peterhcharlton.github.io/pwdb/pwdb.html)、[算法目录](https://peterhcharlton.github.io/pwdb/algorithms.html)、[原始导出程序](https://github.com/peterhcharlton/pwdb/blob/5a0d472706b5f87fa1962fa5d1b8412f4e432315/pwdb_v0.1/export_pwdb.m)。使用 PWDB 数据时请引用其 [2019 年论文](https://doi.org/10.1152/ajpheart.00218.2019)。
- Haemod，[波形分析工具](https://haemod.uk/PWA)、[虚拟受试者数据库](https://haemod.uk/virtual-database)。本转换器仅支持 Charlton 的 PWDB CSV 格式。
- K. Parker，[PU 环法](https://kparker.bg-research.cc.ic.ac.uk/wave_intensity_web/wia-7-1.html) 与 [平方和法](https://kparker.bg-research.cc.ic.ac.uk/wave_intensity_web/wia-7-2.html)。
- CV Physiology，[动脉脉压](https://cvphysiology.com/blood-pressure/bp003)。NTNU，[Blood flow in compliant vessels，第 7 章](https://leifh.folk.ntnu.no/teaching/tkt4150/main.html)。
