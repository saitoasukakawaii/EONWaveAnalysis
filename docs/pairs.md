# 双出口反演与补测流量

当两个 0D 末端同时改变，入口压力可能几乎抵消。给出同一 1D 动脉树前后两种状态的同步压力、流量和已知入口流量，`eon-infer --pair` 会比较一个末端和两个末端的解释能力，并报告剩余歧义。已有单出口用法见[单出口反演](inverse.md)。

关于单次几何更新与迭代选项的区别，见[平均压力工作点](mean-wall.md)。

## 文献和本项目的扩展

沿用 [Alastruey 等的末端参数估计研究（2008）](https://kclpure.kcl.ac.uk/portal/en/publications/lumped-parameter-outflow-models-for-1-d-blood-flow-simulations-ef/)、[55 段波传播模型（2009）](https://doi.org/10.1007/s10665-009-9275-1)及[波形影响因素分析（2012）](https://doi.org/10.1007/s10665-012-9555-z)。平均压力下的线性化依据 [Willemet 与 Alastruey（2015）的管壁关系](https://pmc.ncbi.nlm.nih.gov/articles/PMC4286649/)。更多研究见[作者论文目录](http://haemod.uk/publications)。双出口搜索、测点设计、判定规则和以下扰动试验由本项目实现。入口采用对 2009 年图示的解析近似，均值为 93 mL/s。

![增加一个测点前后的残差、逐组定位和两个独立测点的验证](../validation/pairs18.svg)

## 复现细网格算例

从仓库根目录运行。每一步都需要一个新结果目录。以下路径适用于单配置构建，Windows 发行包另附 PowerShell 示例。

```sh
d=examples/alastruey2009
python3 "$d/inflow.py" > inflow.csv
build/eon-infer --design "$d/arteries.csv" "$d/loads.csv" inflow.csv "$d/sensor-pool.csv" layout \
  --budget 11 --fixed root_mid_p --resistance total --rho 1050 --mu .004 --wall-reference 10000
build/eon-infer "$d/arteries.csv" "$d/loads.csv" "$d/pair2-before.csv" "$d/pair2-after.csv" \
  layout/channels.csv initial --pair --suggest "$d/sensor-pool.csv" \
  --resistance total --rho 1050 --mu .004 --wall-reference 10000
build/eon-infer "$d/arteries.csv" "$d/loads.csv" "$d/pair2-before.csv" "$d/pair2-after.csv" \
  initial/augmented.csv updated --pair --resistance total --rho 1050 --mu .004 --wall-reference 10000
build/eon-periodic updated/operating-tree.csv updated/estimated.csv inflow.csv predicted \
  --resistance explicit --rho 1050 --mu .004 --bins 12
```

1. `--design` 只读基线模型、入口流量和测点池。预算包含固定通道，可多次指定 `--fixed`。测点表两列为 `channel,scale`。名称取自 `full.csv` 的压力或流量列。尺度须为正，压力用 Pa，流量用 m³/s。入口流量是已知驱动，不能列入观测。样例提供入口压力和 27 段非末端血管的中点流量。
2. 前后各取一完整周期，等步长、同相位、时间戳一致、无重复末点。仅需 `t,root_mid_q` 和所选列。先看 `status.csv`，再看 `ranking.csv`。两组组合的误差接近时，`--suggest` 根据第二次入口驱动比较候选的预测波形，输出未选通道的 `suggestions.csv`。它不读取未选通道的观测值。
3. 当最高预测差达到一个测量尺度，程序将首选通道加到 `augmented.csv`。此时须有该通道前后两种状态的测量才能重新拟合。算例已归档全部候选波形。若缺少足够差异或候选，则没有该文件。
4. 只有 `resolved` 导出 `estimated.csv` 和两处末端的 `reflection.csv`。后者含各正频率下的特征阻抗和复反射系数 (Z−Zc)/(Z+Zc)。启用平均压力修正后，按上例使用 `operating-tree.csv` 和显式 Rp、Rd、C 复算。基线复算可将 `estimated.csv` 换成 `baseline.csv`。两次驱动不同时，应分别提供对应流量。

## 求解和判定

- **工作点**。指定 `--wall-reference Pd` 后，先在原始管网求基线平均流量对应的中点压力 P̄。按 s = 1 + (P̄ − Pd)/(2ρc₀²) 更新 A = A₀s² 和 c = c₀√s，固定这个工作点拟合两拍。仅更新一次，`operating.csv` 记录各段结果。Pd 为参考截面积对应的压力。本算例用 10000 Pa，远端流出压力为 0 Pa。原始 Rp = ρc₀/A₀ 保持不变。未指定时直接使用输入的 A 和 c。
- **耦合**。每个频率使用 0D 阻抗 Z = Rp + Rd/(1+iωRdC)。在周期 1D 传输模型中，先计算基线，再逐个将 Rp、Rd 加倍且 C 减半，得到恰好 2Z 的校准负载。下标 j 表示施加校准的出口。用校准解与基线的流量差和通道差，分别除以校准解的该出口流量，构成反馈矩阵 D 和传递矩阵 G 的第 j 列。
- **联合更新**。每对出口只取相应的两行两列 D 及两列 G。令 U 的对角元为 Z′/Z − 1，q 为第二次入口流量驱动下的基线出口流量。在每个频率解 (I − UD)w = Uq，通道负载响应为 Gw。另加两次入口流量不同造成的基线波形差。程序用完整 1D 周期解检查首名预测，一致后输出。这个更新保留两出口的相互影响。
- **拟合**。对所有无序组合进行有界阻尼 Gauss–Newton 迭代，使用解析导数。默认联合估计两处 log Rd 和 log C 的变化，可用 `--fit rd` 或 `--fit c` 单独拟合一类参数。初值包括零变化、两次单出口拟合和不同方向的扰动，倍率范围默认 0.25–4。遍历全部位置组合仍可能遇到参数局部极小值。比较 DC 与前 12 次谐波的复幅值，正频率能量乘 2。按通道尺度归一化后取均方根，除以去除驱动差后的观测均方根得到相对残差。`--ac` 排除 DC。
- **波形**。`fit.csv` 是数值首名的带限差值，即使有歧义也保留。预测等于驱动变化、仅改变第一处、仅改变第二处和交互项之和。两项单独变化均采用第二次入口流量。交互项为联合响应减去两项单独响应，在线性管网中也可存在。
- **选点**。令 J 为基线处的归一化对数参数灵敏度。对每个候选通道累加各频率的 Re(J*J)，其中 * 为共轭转置。加上单位矩阵作正则化，按对数行列式增益贪心选点。随后补测只比较前两名，遇到可交换参数时优先比较首名与交换解。排序依据是预测波形差的带限均方根除以通道尺度。两种准则都不能保证全局最优。

| 状态 | 默认判定，按表中顺序执行 |
|---|---|
| no_signal | 扣除驱动变化后的归一化信号均方根小于 1 |
| poor_fit | 双出口最佳相对残差大于 0.20 |
| single_sufficient | 相比单出口的相对残差下降不超过 0.05，可调 `--min-improvement` |
| ambiguous | 其他组合或互换两组不同倍率后的残差与首名相差不超过 0.01 |
| ill_conditioned | 最小奇异值不超过最大奇异值与信号均方根中较大者的百万分之一 |
| boundary | 首名的参数达到搜索边界 |
| resolved | 通过上述判定，可导出替换负载 |

阈值用于筛选拟合结果，没有统计置信度含义。尤其要检查输入管壁状态、末端拓扑、驱动同步和模型外扰动。位置判定只考虑至多两个变化的出口，其他负载及血管参数视为已知。

## 双网格与留出测点

原生计算使用 EONCardio1D 4381081 的非线性有限体积网络和内置 0D 三元件 Windkessel。粗、细网格分别为 1871、3703 个单元，时间步分别为 50、25 μs。每次从静息启动 14 拍，保留最后一拍 1000 点。第 11 号的 Rd、C 分别乘 0.65、1.35，第 47 号分别乘 1.60、0.70。入口平均压力仅上升约 5.26 Pa。

| 观测方案 | 细网格首名和次名相对残差 | 两套网格判定 |
|---|---|---|
| 仅入口压力 | 信号低于尺度 | 无法定位 |
| 入口压力、42 和 43 段流量，原始几何 | 17.33%、18.64% | **误定位到 40 和 47** |
| 同三路，修正平均压力 | 9.74%、10.47% | 3 个竞争组合，真值排名第 7 |
| 原有分布式 11 路，修正平均压力 | 13.09%、15.45% | 11 和 47 |
| 自动选择 11 路，修正平均压力 | 12.94%、12.96% | 11 和 47、8 和 47 难区分 |
| 再测第 9 段中点流量 | 12.79%、30.10% | 11 和 47 |

补测后细网格估计第 11 号 Rd、C 倍率为 0.6516、1.2242，第 47 号为 1.5755、0.6599。11 号顺应性仍低估约 9.3%。入口压力交互项峰值约 2.25 Pa。第 11、47 段中点流量完全排除在测点池外。粗网格上用反演负载重新跑 14 拍，两个留出测点流量变化的相对 L² 误差从线性预测的 9.59%、10.48% 降到 7.44%、8.28%。细网格只做了线性预测。误差按同一 0–12 Hz 频带内的差值计算。

[各网格与布局](../validation/pair-native.csv) · [选点增益](../validation/pair-design.csv) · [补测排序](../validation/pair-suggestions.csv) · [局部反射谱](../validation/pair-reflection.csv) · [留出波形](../validation/pair-held.csv) · [误差](../validation/pair-replay.csv)

## 另作 14 组周期模型试验

按负载表顺序将前 14 个出口与后 14 个逐项配对，每个出口参与一次，倍率同上。周期模型采用 2.5 ms 管壁黏弹时间、每拍 128 点。各方案共用相同数据。加噪试验在前后两拍独立添加高斯噪声，压力标准差 10 Pa，流量标准差 0.1 mL/s，随机种子 18047。仅对歧义且建议通道达到尺度的试验增加一次测量。

| 正确且唯一定位 | 固定 11 路 | 自动 11 路 | 自动后最多补 1 路 |
|---|---:|---:|---:|
| 无噪声 | 5/14 | 6/14 | 7/14 |
| 加噪声 | 1/14 | 1/14 | 4/14 |

其余均未确定。加噪条件下有 4 组触发补测，其中 3 组成功消除歧义。该样本只覆盖 378 种组合中的 14 种，每组使用一次噪声实现。不可据此估计普遍准确率或临床性能。[逐组记录](../validation/pair-sweep.csv)

## 重算

```sh
python3 tools/validate_pairs.py build/eon-infer build/eon-periodic results
python3 tools/plot_pairs.py pairs.png results
```

第一条仅使用 Python 标准库和已构建的程序。默认复用归档的前后两拍和粗网格复算波形，逐项检查复算负载与本次反演结果一致。若要重新求解所有非线性波形，另选新目录并追加 `--native path/to/eon-wave-55`。可用 `--baseline DIR` 复用 DIR 下 grid1、grid2 的基线。第二条需要 Matplotlib 和中文字体。
