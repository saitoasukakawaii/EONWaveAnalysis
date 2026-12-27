# 双通道压力与 TBADFlow 体外核验

**公开压力记录复现了论文表 1 的九个入口压力值和图 7 对应的三个跨腔压差极值。** 在原相位下，原体模及缩小入口的真腔压力整拍高于假腔，缩小出口时则相反。仅允许 2.5 ms 的相对时差，就有两对测点无法保证整拍同号。这里讨论体外压差，不能据此推断破口流向、临床风险或治疗方案。

![三种体模的压差与首次触零时差](../validation/tbadflow.svg)

## 比较对象

采用 [Zimmermann 等，Scientific Reports，2023，表 1、图 7 及正文](https://www.nature.com/articles/s41598-023-49942-0.pdf#page=11)的**实测**值。论文在原型、缩小入口、缩小出口三种模型的 12 个位置采集压力，泵频为 60 次/分。记录包含入口、出口和五对腔内测点。三种模型分别调整了下游阻力，不能把模型间的全部压力差异都归因于破口面积。

[TBADFlow 数据集](https://doi.org/10.25740/tz375fg1985)的 `cathPressure.zip` 含 36 个制表符分隔的文本文件，每个 2,000 行，间隔 2.5 ms。论文写明每处获得三组五拍记录，公开包每个测点只有一条五拍序列。只使用这条序列，未假设三个重复之间的关系。按原时间轴逐相位平均五拍，保留 400 点。不同位置没有额外的对峰、时间平移、零点校准或平滑。不能由文件时间栏确定各测点同步采集。

| 体模 | 实测入口收缩 / 舒张 / 平均，mmHg | 真腔减假腔代表极值，mmHg | 发生位置与相位 | 分别删一拍后该处极值范围，mmHg |
|---|---|---:|---|---|
| 原体模 OR | 126.4 / 60.0 / 86.1 | +7.872 | 第 1 对，245 ms | 7.790 至 7.964 |
| 缩小入口 EN | 137.7 / 69.9 / 96.2 | +14.586 | 第 1 对，225 ms | 14.542 至 14.649 |
| 缩小出口 EX | 142.1 / 73.5 / 98.9 | −13.188 | 第 5 对，245 ms | −13.276 至 −13.122 |

按论文报告的方向在五对测点和完整周期中取极值，并核对极值位于周期前半段。12 项与论文一位小数的差均小于 0.05 mmHg，最大约 0.04682 mmHg。删拍检查对两条压力序列独立地各去掉一拍，比较全部 25 种组合。它衡量当前记录的重复性，不能代替重复实验或置信区间。

[12 项核验](../validation/tbadflow-anchors.csv) · [15 个位置的极值、均值及重复性](../validation/tbadflow-sites.csv) · [时钟和零点敏感性](../validation/tbadflow-sensitivity.csv)

## 成对压力命令

```sh
build/eon-wave --pressure-pairs pairs.csv results/pressure --period 1 \
  --timing-bound .0025 --offset-bound 133.322387415
```

输入表头必须是 `pair,t,p_a_pa,p_b_pa`。每个标签使用字母、数字、短横线或下划线。时间为秒，压力为 Pa。每对记录有相同的相位起点和时钟，按时间严格递增且等间隔，包含一个或多个完整的半开周期，每拍至少 16 点。允许不同标签交错。例中的相对时差上限为 2.5 ms，两个通道之间的差分零点偏差上限为 1 mmHg，两个选项均默认零。周期需显式指定。此模式不需要流量或拓扑。

- `pressure_pairs.csv` 记录时间原点、周期、拍数、每拍点数、通道统计、平均压差、极值及首次出现的相位、连续时间上下界和符号。通道统计先求相位均值，再调用 [`analyze_pressure`](cohort.md)。`residual_rms_pa` 为全部原始拍相对本通道相位均值的 RMS。
- `critical_shift_s` 为在所给差分零点偏差下首次允许两条曲线相等的最小绝对相移。始终搜索半个周期，独立于 `--timing-bound`。0 表示原相位就可能触零，空白表示任意相位下压力范围均分离。该列用数学触零条件，符号判别另计舍入保护量。
- `pressure_cycle.csv` 为相位平均后的压力、A 减 B 压差和每个 A 采样时刻的上下界。全局极值还检查 B 的折点，可能比此表中逐行的界更宽。
- [C++ 接口](../include/eonwave/pressure_pair.hpp) `analyze_pressure_pair(t,a,b,period,timing,offset)` 与命令行共用实现。

## 时差和零点

设 $A,B$ 是平均周期的分段线性插值，$T$ 为周期。考虑所有 $D(t)=A(t)-B(t+\delta)+e$，$|\delta|\le\tau\le T/2$，$|e|\le E$。时间按周期回绕。平均压差对常数相移不敏感，零点偏差可使均值变化至多 E。局部峰值和整拍符号会受两者影响。

在每个横、纵时间折点划分的矩形内，$A(t)-B(u)$ 是仿射函数。矩形与 $|t-u|\le\tau$ 的交集，其顶点必在 A 或 B 的折点线上。程序分别沿两组折点检查滑动窗口极值，含非整数步的左右端点。用单调队列使工作量与采样数成正比。[独立测试](../tests/pressure_pair.py)用八倍细分网格穷举可行时移，包括首尾、半周期、奇数长度和通道互换。

全局下界严格为正或上界严格为负，并超过数值保护量时分别记 `positive` 或 `negative`。若分别存在两个可保证相反符号的相位，记 `changes_sign`。这是充分条件。其余记 `unresolved`。这些判据只覆盖平均波形、所设相移和差分零点范围。

| 相对时差上限 | 差分零点上限 | 能保证整拍同号的测点对数 |
|---:|---:|---:|
| 0 ms | 0 mmHg | 15 / 15 |
| 2.5 ms | 0 mmHg | 13 / 15 |
| 5 ms | 0 mmHg | 6 / 15 |
| 10 ms | 0 mmHg | 0 / 15 |
| 0 ms | 1 mmHg | 10 / 15 |
| 2.5 ms | 1 mmHg | 8 / 15 |

求临界时差时，由于允许相移窗口随半径扩大而包含此前全部可能性，可以二分搜索首次触零的整数步宽度，随后分别固定两条曲线的折点，在最后一个采样间隔内求交。总时间复杂度为 $O(N\log N)$，内存为 $O(N)$。验证脚本从两组折点向左右逐个搜索，另有随机测试穷举所有折点和线段。差分零点为零时，各对测点的临界时差在 1.92 至 7.94 ms。亚采样间隔的结果依赖线性插值。这些数值衡量波形敏感性，不表示实验实际时差，也不代表设备精度。

## 来源、许可和复算

Zimmermann, J. and Baeumler, K. (2023). [TBADFlow: FSI simulations and MRI data of Type B Aortic Dissection Models](https://purl.stanford.edu/tz375fg1985). Stanford Digital Repository. Provided by the Stanford University Libraries. 数据集采用 [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/)。本页的统计表和图为对原记录进行平均、作差、删拍和敏感性计算得到的衍生成果，保留来源及非商业许可说明。原始波形未收入源码。另见[数据清单](https://purl.stanford.edu/tz375fg1985/iiif/manifest)和[论文](https://doi.org/10.1038/s41598-023-49942-0)。

```sh
curl -fL https://stacks.stanford.edu/file/tz375fg1985/cathPressure.zip -o cathPressure.zip
python3 tools/validate_tbadflow.py build/eon-wave cathPressure.zip results/tbadflow
python3 tools/plot_tbadflow.py results/tbadflow/tbadflow.svg
```

[复算脚本](../tools/validate_tbadflow.py)只依赖 Python 标准库。先核验 SHA-256 `4f69989adf5cef224df73de1803edf9ba0102daab0cba7347648d8f4df359f14`，再逐点检查时间和有限值。换算使用 1 mmHg = 133.322387415 Pa。输出目录中 `pairs.csv` 是转换后的原始时间序列，`run0` 保留无偏差假设的完整结果。作图读取项目已保存的统计表，需 Matplotlib 与中文字体。
