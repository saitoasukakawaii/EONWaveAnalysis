# 黏弹性管网的时域波追踪和心拍历史

`eon-track --loads` 在单入口树中计算有损的 1D 压力、流量及前后向压力。末端可接纯电阻或 0D 三元件 Windkessel（RCR）。可分别查看管壁色散、外周反射，以及前几次射血对当前波形的贡献。

- [Alastruey 等（2011），式 1–5、表 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC3278302/)给出 Voigt 材料模型和 37 段硅胶管参数。
- [Alastruey 等（2009）](https://doi.org/10.1007/s10665-009-9275-1)给出第二组算例的 55 段动脉、末端参数和波追踪背景。跨拍及外周分解参考 [Willemet 与 Alastruey（2015）](https://doi.org/10.1007/s10439-014-1087-4)。可从[作者目录](http://haemod.uk/publications)查阅相关工作。
- 本项目采用[卷积求积法](https://people.math.ethz.ch/~hiptmair/Seminars/CONVQUAD/Articles/LUB04.pdf)把线性传播模型用于从静息启动的短脉冲和连续多拍。论文的非线性间断 Galerkin 求解器及实验泵波形未在此复现。

![硅胶管频率响应与动脉树的跨心拍波形](../validation/dispersion.svg)

## 直接使用

在仓库根目录构建后运行。Windows 多配置构建的程序通常位于 `build/Release` 下。选择尚不存在的输出目录。

```sh
d=examples/alastruey2009
python3 "$d/inflow.py" > build/beat.csv
build/eon-track "$d/arteries.csv" 1 27 .5 18 results/history \
  --loads "$d/loads.csv" --resistance total --inflow build/beat.csv \
  --rho 1050 --wall-time .0025 --mu .004 --beats 18 --substeps 2

build/eon-track "$d/arteries.csv" 1 27 .5 .5 results/pulse \
  --loads "$d/loads.csv" --resistance total --inflow "$d/pulse40ms.csv" \
  --rho 1050 --wall-time .0025 --reflections --substeps 2
```

第一条在第 27 段中点取样并重复 18 拍。第二条只考虑壁黏性，计算各末端对短脉冲的贡献。前者与图 C、D 对应。两条命令均使用本库的 1D 传播和 0D 负载，无需额外链接原生有限体积程序。

### 参数与数据

- 位置参数依次为[几何表](../examples/alastruey2009/arteries.csv)、发射边、测量边、沿边位置（0 至 1）、覆盖整段记录的时窗秒数和新目录。树需按父先子后、从入口向末端排列。第一行是唯一的发射边。出口反射系数留空或填 0，负载通过表指定。
- `--loads` 选择有色散的求解器。`--rcr` 单独使用时保留[原特征线算法](rcr-tracking.md)，可处理环路。若加 `--dispersive`、壁参数、`--mu`、`--profile` 或 `--beats` 则切换至此处的树状算法。不与路径枚举、阈值、路径预算和途经节点选项混用。
- `--resistance total|distal|explicit` 沿用 [RCR 参数含义](rcr-tracking.md)。`--resistance pure` 读取 `id,r_pa_s_m3`。每个末端对应一个正电阻或一个 RCR。total 或 distal 模式下，Rp 取实数参考阻抗 ρc/A，在有损模型中可产生频率相关的反射。
- `--wall-time` 指定全网 τ（秒），`--walls` 接收逐段覆盖表 `id,wall_time_s`。默认 τ = 0。`--mu` 为动力黏度（Pa·s），默认 0。`--profile` 可取速度剖面指数 m（默认 9）或 `womersley`。密度 `--rho` 默认 1060 kg/m³，两个算例均显式给定 1050。
- `--inflow` 读取等间隔的 `t,q_m3_s`，施加流量边界。入口系数留空、填 0 或 1，此时均使用 +1。`--drive` 读取 `t,pf_pa`，注入前向压力，保留入口指定的实反射系数。若输入已有再反射，系数设为 0。
- `--beats N` 将一个半开周期重复 N 次。输入的末点不重复下一拍的首点，周期为样本数乘采样间隔。默认 1，亦可直接输入连续非周期记录。求解从静息开始，建议首样本为零。记录末点即输出末点，需要观测停流过程时在输入中补零。
- `--substeps N` 在输入样本之间线性插值，每个间隔计算 N 个子步，结果仍按输入采样率输出。默认 1。增加子步能减小时间离散误差，原输入中遗漏的高频成分无法据此恢复。
- `--shifted-cq` 在弹性管段上先提取整步传播时延，再对剩余响应应用 BDF2。壁时间常数为正的管段仍使用标准算法。见[单脉冲与 55 段树的对照](single-pulse.md)。

| 文件 | 读法 |
|---|---|
| `response.csv` | 注入压、测点 Pf、Pb、总压、流量。给定流量时，注入压为动态阻抗与入口流量的卷积 |
| `peripheral.csv` | conduit 为全频段吸收出口对照，single 为恰好一次外周反射，repeated 为至少两次，peripheral 为后两者之和 |
| `components.csv` | 加 `--reflections` 后按最后反射的外周出口给出分量。按 t 逐列求和重建 peripheral |
| `history.csv` | N > 1 时输出每拍相位、本拍输入贡献 current、先前输入贡献 past。两者相加得完整信号 |
| `materials.csv` | 各段长度、面积、波速、最终采用的壁时间常数和末端参数 |
| `report.md` | 驱动、测点、时间步、变换长度及可选的分组重建误差 |

## 计算方法

[公共接口](../include/eonwave/dispersive.hpp) · [数值实现](../src/dispersive.cpp) · [解析与回归测试](../tests/dispersive.py)

令 s 为 Laplace 变量，A 和 c 取各段静息参考值。按单位长度定义惯性 L、顺应性 C、黏性阻力 R，得到

```text
L = ρ/A                        C = A/(ρc²)
R = 2π(m+2)μ/A²                Y(s) = s C/(1+s τ)
γ(s) = sqrt((R+s L) Y(s))      Zc(s) = γ(s)/Y(s)
H(s) = exp(−γ(s) ℓ)            Zout(s) = Rp + Rd/(1+s Rd Cout)
```

`--profile womersley` 将上式的 R+s L 整体替换为[圆管纵向阻抗 S(s)](womersley.md)，在每个卷积求积点计算复响应。下文原有算例均采用固定剖面。

取沿传播方向衰减的平方根分支。每段用 H 表示穿越长度 ℓ 的传播因子，分叉处满足压力连续和流量守恒。自末端向上合并输入导纳，再从入口向下求各支压力。测点按实际分数位置分别传播前后向波，Q = (Pf − Pb)/Zc。给定流量时入口 Pf = Zc Q + Pb。

替换全部外周阻抗为各段的动态 Zc(s) 得到吸收对照。计算一个出口发出的波对测点的影响时，在此吸收网络中保留分叉和入口的任意再反射。用吸收解的末端入射压乘局部反射系数得到首次外周回波，用完整解的末端入射压计算按最后反射出口划分的贡献。程序从测点反推各出口的传递系数，所有出口共用同一次树遍历。切勿把各组压力峰值、功率或波强直接相加。

设内部步长为 h，二阶后向差分卷积求积采用 s = [(1−ζ) + (1−ζ)²/2]/h。FFT 长度 M 为至少覆盖内部时序四倍长度的最小二次幂。取 |ζ| = exp(−30/M) 并对输入、输出作相反的指数加权，抑制末端绕回。该变换用于求瞬态卷积，无周期稳态初值。分出口明细会为每个出口额外保存三个半谱，长记录先关闭 `--reflections` 可减少内存。

在相同驱动逐拍重复的线性模型中，每拍当前输入产生的响应等于第一拍的同相位响应。因此 past = 完整响应 − 第一拍同相位响应。该历史分量包含管段传播、反射和电容储能。它与按反射位置划分的分量重叠，两种分解不能交叉相加。测试额外执行一次停流计算，核对先前输入的独立响应。

**解释边界。** 有流体黏性时，Zc 在趋近直流时可随频率降低而增大。非零平均流量下的方向压力基线会随记录长度变化。跨拍收敛应看总压、总流量，或比较相同频带的扰动。数值色散会使陡峭波头展宽，估计传播时延前应缩小步长复核。模型忽略强非线性、黏弹性之外的复杂壁效应和三维二次流。

## 实验一　37 段硅胶管

[原始参数表](../examples/alastruey2011/table2.csv) · [逐频幅相差](../validation/cq37.csv) · [三处测点对照](../validation/cq37-check.csv)

沿用[原频域算例](valve-wall.md)的渐缩段分段方法。每条渐缩血管取 9 个单元，共 213 段，16 个纯电阻出口。逐段取 τ = Γ/(ρc²√A)，流体黏度 0.0025 Pa·s。入口为 1–20 Hz 各 1 mL/s 的合成正弦叠加，零均值。时域以 4 kHz 从静息计算 16 个 1 秒周期，取末周期 Fourier 系数与独立的 `eon-periodic` 稳态解比较。后者以 128 Hz 采样并保留全部 20 个输入谐波。以各频点流量复系数组成向量，使用二范数比较。

| 测点 | 黏弹性 / 弹性 1–4 Hz | 黏弹性 / 弹性 5–20 Hz | 黏弹性时域相对稳态的复系数 L² 差 |
|---|---:|---:|---:|
| 15 胸主动脉 I | 99.27% | 76.14% | 0.039% |
| 24 左肾动脉 | 100.44% | 29.76% | 0.167% |
| 30 右髂股动脉 III | 90.50% | 54.57% | 0.047% |

三处测点两种壁模型中，第 15 和 16 周期的流量相对差均小于 0.0031%。频带内的增益变化同时受到传播与反射干涉影响。结果限于这些测点和参数，不能直接解释为人体衰减率。

## 实验二　55 段动脉与 28 个 RCR

[逐拍指标](../validation/cq55.csv) · [第 18 拍逐点分解](../validation/cq55-history.csv) · [弹性极限对照](../validation/cq55-elastic.csv)

采用 [2009 年的几何与总阻力解释](periodic.md)，使用[根据论文图形重建的流量](../examples/alastruey2009/inflow.py)，平均 93 mL/s，采样 1 kHz，周期 1 s。为考察黏弹性，另设统一壁时间常数 2.5 ms 和流体黏度 0.004 Pa·s。这两个参数是本项目的对照设定。以同一线性模型的 120 谐波周期解为参考，不平移波形，分母取参考波形的 L² 范数。

| 第 27 段中点 | 1 ms 步长，第 18 拍 | 0.5 ms 步长，第 18 拍 |
|---|---:|---:|
| 压力相对 L² 差 | 0.00681% | 0.00179% |
| 流量相对 L² 差 | 0.01971% | 0.00533% |

细步长下，该拍平均压力为 13.566 kPa，前 17 拍贡献 6.920 kPa，占 51.01%。压力按固定下游参考值计算，改变参考值会改变该比例。这组对照检验同一模型的两种数值解法，还包含有限拍数、谐波截断与输入插值误差。

另将壁时间常数和黏度同时设为零，用 [0.15 的 40 ms 脉冲和归档的原生 1D 细网格结果](rcr-tracking.md)复核。入口后向压、第 27 段压力与流量的外周分量相对差分别为 0.112%、0.193%、0.185%。原生对照仅覆盖无损弹性极限。本次没有采用实测患者波形。

## 重建全部结果

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j2
ctest --test-dir build --output-on-failure
python3 tools/validate_dispersive.py build/eon-track build/eon-periodic results/dispersive
python3 tools/plot_dispersive.py results/dispersive/figure.svg results/dispersive
```

[核验脚本](../tools/validate_dispersive.py)只依赖 Python 3 标准库，生成两组对照、驱动和硅胶管网格。绘图需要 Matplotlib 和中文字体。省略绘图命令最后的目录参数可直接读取仓库中的验证表。
