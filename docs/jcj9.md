# 九段动脉的原始入口、周期收敛与 RCR 迁移

[受控三频试验](graph9.md)保留几何并人为改变流量幅值。本页恢复 `jcjWK_inlet.dat`、7,332.71 Pa 的外压和五个 RCR。先用历史文件固定全部参数，再独立校准两组新负载。入口、调参目标、测点和比较指标分开记录。参照均为 EONCardio1D 非线性数值解，不能据此判断人体误差。

![归档工况下的逐拍误差与九个站点的整拍流量误差](../validation/jcj9.svg)

## 为什么延长到 68 拍

历史 `input/jcjWK9/jcjWK9_new.yaml` 使用 1 mm 的网格目标、50 µs 固定步长，默认运行 10 拍。五组[显式近端电阻、远端电阻与顺应性](../validation/jcj9-loads.csv)均满足 $R_d C=4.168792$ s，心动周期为 1 s。初始管内压力等于外压，RCR 电容从零压启动。[Pfaller 等（2021）关于周期收敛的分析](https://pmc.ncbi.nlm.nih.gov/articles/PMC9831274/)说明，慢负载下相邻拍变化可能低估剩余漂移。单个 RCR 的指数衰减公式不直接给出九段非线性树的误差。

保留原空间和时间积分设置，把 606 个单元的算例延长到 68 拍。每 20 步取样一次，每拍 1000 点，使用右闭区间 $(0,1]$。偶数网格将中点两侧相邻单元线性插值，奇数网格直接读中点。先逐单元验证 $Q=AU$ 和平方根壁面关系，再插值。下列数值采用九个中点合并的相对 L² 误差，分母分别用上一拍和第 68 拍。

| 拍数 | 升主动脉中点平均压 Pa | 压力对上一拍 | 压力对第 68 拍 |
|---:|---:|---:|---:|
| 10 | 7,281.10 | 2.311% | 8.217% |
| 14 | 7,681.73 | 0.879% | 3.332% |
| 20 | 7,884.42 | 0.220% | 0.861% |

[逐拍记录](../validation/jcj9-beats.csv)中，压力差首次低于 1% 的时间分别为第 14 拍和第 20 拍。第 68 拍是有限时长的参照。最后两拍各场、各点最大相对差低于 $4.33\times10^{-8}$。早期拍数得到的流量差更小，第 10 拍对末拍仅 0.183%，单独查流量容易过早停止。

## 固定负载，比较传播模型

- 入口 16,385 个节点，含首尾。对 $[0,1)$ 的 16,384 点做 DFT，平均流量 67.65480 mL/s，保留[前 96 次及直流](../validation/jcj9-drive.csv)。原生计算使用完整的分段线性入口。
- `jcjWK9.yaml` 给定几何及校准目标。`jcjWK9_new.yaml` 给出历史负载。把每支 $R_p+R_d$ 乘以该支分流比例，核对结果与历史 `tuneWK.log` 第 238 次迭代的总阻力一致。以上两套 YAML 的初始电阻、顺应性及网格不同。
- 使用[原壁面参数与指数半径](graph9.md)，取 $\rho=1060$ kg/m³、$\mu=0.004$ Pa·s、固定九次速度剖面，静脉端压力为零。`--mean-wall 7332.71` 指定的是参考截面积对应的管内压力。舒张压拟合目标 6,237.82 Pa 可低于它。
- [时域网格对照](../validation/jcj9-grid.csv)使用 MC 重构、平衡格式、CFL 0.5 和 `exponential_mean` 负载，分别取 211、411、815 个单元。后两者的压力、流量相差 0.0068%、0.0266%。用原始离散设置延长到 68 拍的结果对最细网格相差 0.0021%、0.0360%。
- 两拍数据用三次样条插到每拍 1024 个半开相位点，不移动峰值。保留细网格末拍的[双边谱正半轴](../validation/jcj9-native.csv)及[高次剩余 RMS](../validation/jcj9-tail.csv)。`validate_jcj9.py` 还原低频波形，利用正交性将高频剩余能量同时加入误差和参照的平方范数。AC 先逐站减去周期均值。面积、流量和压力分别比较。

下表为 129 片 / 段、96 阶、九个中点整拍相对 L² 百分数。CSV 内保存比例值。[分片与谐波上限](../validation/jcj9.csv) · [各站结果和实际分流](../validation/jcj9-sites.csv)

| 管壁和阶数 | 压力 | 压力 AC | 流量 | 流量 AC | 面积 |
|---|---:|---:|---:|---:|---:|
| 参考几何线性解 | 1.0936 | 4.1699 | 2.1758 | 2.4960 | 1.1046 |
| 平均压力线性解 | 1.0217 | 3.8718 | 2.0707 | 2.3753 | 0.1634 |
| 二阶 | 0.1952 | 0.7377 | 0.4336 | 0.4974 | 0.0258 |
| 三阶 | 0.0446 | 0.1646 | 0.1275 | 0.1462 | 0.0058 |

合并误差更受大流量血管影响。头臂干自身的流量误差从线性解的 5.75% 降到二阶的 1.26%、三阶的 0.27%。[公开 ADAN56 对照](third-order.md)中，三阶结果受入口频带明显影响，不能直接推广这里的排序。

## 单独校准与网格迁移

用[原生计算版本 A](../validation/jcj9-sources.sha256)原样执行 `jcjWK9.yaml`，在默认 40 拍内未满足压力极值稳定条件。只将 `maxCycles` 提高到 160 后，1,000 次参数迭代耗尽，未生成收敛配置。上述历史文件不能当成本次求解成功的凭据。

另用[含 Broyden 选项的版本 B](../validation/jcj9-tuning.sha256)校准。依照 [Xiao、Alastruey 和 Figueroa 的 Windkessel 分配方法](https://doi.org/10.1002/cnm.2598)，以目标舒张压下的出口面积和波速计算 $R_{p,j}=\rho c_{d,j}/A_{d,j}$。固定目标比例 $f_j$，由 $R_{d,j}=R_T/f_j-R_{p,j}$ 及 $C_j=C_p R_T/R_{d,j}$ 重建[五组负载](../validation/jcj9-tuned-loads.csv)，逐项核对求解器写出的值。实际分流会受沿程阻力影响。

- 目标为升主动脉**入口面**的舒张压 6,237.82 Pa 和收缩压 13,365.94 Pa。`tolerance=0.0001` 同时检查舒张压和脉压的相对差。版本 B 使用 [Broyden 更新](https://math.unm.edu/~vageli/courses/Ma576/Broyden_65.pdf)、`warmStart=inlet_shift`、`periodicTol=1e-6`，随后独立冷启动，至少运行 64 拍。求解器版本、时间步和更新策略均改变，无法单独归因于其中一个因素。
- `fixed` 保留原 10 mm 网格目标及原积分法，固定步长 250 µs。`balanced` 采用 211 个单元、MC 重构、平衡格式、`exponential_mean` 与 125 µs 步长。[冷启动核对](../validation/jcj9-tuning.csv)两者均用 9 次参数评估，在第 68 拍通过，舒张压和脉压相对差均低于 0.0013%。
- 随后把每组 $R_p,R_d,C$ 固定不动，各自重新做 815 单元、变步长、68 拍计算。对各自的细网格参照，[三阶中点压力和流量误差](../validation/jcj9-transfer.csv)约为 0.044%、0.124%。这里衡量给定负载后的波形一致性。CSV 最后两列为频域入口极值，与前述原生校准网格上的入口面极值分别保存。

## 谐波平衡与两套网格

继续使用历史五组负载与相同的入口。按[周期漂移与渐近误差的区别](https://arxiv.org/pdf/2102.00107#page=6)，分别检查末两拍差、时间与空间离散、管道几何分片。以下以[版本 A](../validation/jcj9-sources.sha256)在 815 个单元上的解为起点，另取 0.375 和 0.1875 mm 的网格目标。每段单元数向上取奇数，保留中点。三次计算的 MC、平衡格式、CFL 0.5 与 RCR 积分方式相同。变步长随网格改变，无法由这组结果单独估计时间误差。[两次加密](../validation/balance9-levels.csv)的末两拍最大相对差均在 $4.33\times10^{-8}$ 以内。

[谐波平衡](harmonic-balance.md)与三阶解均采用平均压力几何、96 阶入口和响应。下表为九个中点的整拍相对 L² 百分数，包含直流。列名中的片数均为**每段**的几何分片数。

| 时域单元数 | 三阶流量，129 片 | 谐波平衡流量，129 片 | 谐波平衡流量，257 片 | 谐波平衡压力，257 片 | 谐波平衡面积，257 片 |
|---:|---:|---:|---:|---:|---:|
| 815 | 0.12747 | 0.02814 | 0.02784 | 0.006804 | 0.000932 |
| 1,623 | 0.12154 | 0.01469 | 0.01424 | 0.003485 | 0.000479 |
| 3,235 | 0.11907 | 0.00813 | 0.00738 | 0.001927 | 0.000267 |

**最后一次时域加密带来的变化，与两种方法之间的差接近。** [逐级对照](../validation/balance9-grid.csv)只比较直流至 96 次，将九站的波形拼接成实向量。令 $a,b$ 为同一方法加密前后的结果，$c$ 为另一方法的最细解。`step_pct` 和 `after_pct` 分别为 $\|a-b\|$、$\|b-c\|$ 除以 $\|c\|$ 的百分数，`cosine` 是 $a-b$ 与 $b-c$ 的夹角余弦。时域从 1,623 到 3,235 单元，流量变化 0.00700%，与 257 片解相差 0.00732%，余弦 0.968。频域从 129 到 257 片，流量变化 0.00185%。两次比较各自的分母不同。这里的 0.00738% 不能解释为相对连续解的误差上限。

[整拍误差分解](../validation/balance9-split.csv)单独列出直流、1–96 阶及更高次。各项均以时域整拍二范数归一，平方和等于总误差的平方。257 片对 3,235 个单元的流量三项为 0.000115%、0.007318%、0.000942%。[新增参照频谱](../validation/balance9-native.csv)仅存至 96 次，以上的[剩余 RMS](../validation/balance9-tail.csv)足以计算整拍差，但缺少在两套时域网格间逐频相减所需的相位。

历史负载、257 片时还可用[端口功率](harmonic-balance.md#末端负载吸收多少功率)交叉检查。以共同流出压为零，入口静压功率 0.78660 W，动能通量 0.00866 W。五个 RCR 的近、远端电阻分别耗散 0.32813 和 0.44692 W，出口动能通量合计 0.01307 W。两端之差约 7.15 mW，与沿程摩擦的积分一致。五个电容的周期平均储能共 0.93155 J，整拍净变化为零。

固定 129 片和 96 阶，将前述 `fixed` 与 `balanced` 两组新校准的 RCR 分别代入。对各自 815 单元参照，谐波平衡流量差分别为 0.0280985% 和 0.0280992%，三阶为 0.12432% 和 0.12434%。两组负载来自同一压力目标，不能把它们视为独立的生理样本。

[全部评分，比例值](../validation/balance9-scores.csv) · [129 片的逐站对照](../validation/balance9-sites.csv) · [积分方程和功率](../validation/balance9-power.csv)

## 复算

仅使用内置频谱需要 Python 标准库和 `eon-periodic`。输出目录使用新路径。

```sh
python3 tools/validate_jcj9.py build/eon-periodic results/jcj9 --check
python3 tools/validate_balance9.py build/eon-periodic results/balance9
python3 tools/plot_jcj9.py validation results/jcj9/jcj9.svg
```

绘图另需 NumPy、Matplotlib 和中文字体。从 EONCardio1D 重新取样另需 NumPy、SciPy、PyYAML、原始输入目录及上文相应的原生求解器。源仓库以 `fcc798a4fb11fbdaa15e1a2d2eb947f101cd438e` 为基础，两个可执行文件各含本地改动，具体构建以摘要为准。版本 B 需支持 `tuneWindKessel.update=broyden` 和末端逐拍记录。

```sh
python3 tools/reference_jcj9.py "$SOLVER_A" results/native9-archive
python3 tools/validate_jcj9.py build/eon-periodic results/jcj9-native --reference results/native9-archive
python3 tools/reference_jcj9_tuning.py "$SOLVER_B" build/eon-periodic results/jcj9-tuning
python3 tools/reference_balance9.py "$SOLVER_A" results/refined9
python3 tools/validate_balance9.py build/eon-periodic results/balance9-native \
  --refined results/refined9 --transfer results/jcj9-tuning
```
