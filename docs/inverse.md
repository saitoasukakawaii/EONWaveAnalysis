# 多测点反演单个 RCR 末端的变化

给定同一棵动脉树两种状态下的入口流量和同步波形，`eon-infer` 比较各出口的解释能力。它估计哪个三元件 Windkessel（RCR）出口的远端电阻 Rd 或顺应性 C 发生了变化。可以同时估计两者，近端电阻 Rp 始终固定。

方法以 [Alastruey 等（2008）的外周阻力、顺应性及参数估计研究](https://kclpure.kcl.ac.uk/portal/en/publications/lumped-parameter-outflow-models-for-1-d-blood-flow-simulations-ef/) 和 [2012 年的压力与流量波形分析](https://doi.org/10.1007/s10665-012-9555-z) 为依据。几何与基线负载沿用 [2009 年 55 段动脉模型](https://doi.org/10.1007/s10665-009-9275-1)。相关研究收录在[作者目录](http://haemod.uk/publications)。配对差值、单出口搜索、判定阈值与以下验证实验均由本项目设计。

![单出口反演、测点布局与未参与拟合的两条波形](../validation/inverse17.svg)

## 快速复算

在仓库根目录执行，Windows 多配置构建可将程序路径换成 `build/Release/eon-infer.exe`。每个结果目录都应使用新路径。

```sh
d=examples/alastruey2009
build/eon-infer "$d/arteries.csv" "$d/loads.csv" "$d/inverse2-before.csv" "$d/inverse2-after.csv" \
  "$d/root-sensor.csv" results/root --resistance total --rho 1050 --mu .004 --bins 12
build/eon-infer "$d/arteries.csv" "$d/loads.csv" "$d/inverse2-before.csv" "$d/inverse2-after.csv" \
  "$d/branch-sensors.csv" results/branches --resistance total --rho 1050 --mu .004 --bins 12
```

两条命令都读取 3703 单元的相同波形。第一条只拟合入口压力，输出 `ambiguous`。第二条另用第 42 和 43 段中点流量，输出 `resolved`，位置为 47。入口流量是两个算例共同的驱动。

### 输入

1. 几何为父先子后的单入口树，使用[现有图格式](tracking.md)。基线 0D 参数用 `--resistance total|distal|explicit` 声明，[三种模式](rcr-tracking.md)均支持。total 模式先分出 Rp = ρc/A，然后改变余下的 Rd。不能直接把总阻力乘以 Rd 倍率。
2. before 和 after 是两个状态各自的完整周期。首列建议为 `t`（秒），必须提供 `root_mid_q`（入口流量，m³/s）。测量列名沿用 `eon-periodic` 或 `eon-wave-55` 的 `full.csv`。入口压力为 `root_mid_p`，第 43 段中点压力及流量为 `m43_mid_p`、`m43_mid_q`。压力单位 Pa，流量沿树向外为正。只读取选择的测量列和驱动、时间。可直接输入完整表。
3. 两拍均匀采样，时间网格相同，使用半开周期，末点不重复下一拍首点。要求同一相位定义、相同压力基准、几何、壁模型和下游参考压力。入口流量可以变化。程序不估计采集时差，不自动对齐波形。
4. 通道表有 `channel,scale` 两列。scale 为该通道的正数尺度，与信号单位一致，用来平衡不同量纲。[三通道示例](../examples/alastruey2009/branch-sensors.csv) 对压力使用 10 Pa，对流量使用 10⁻⁷ m³/s，即 0.1 mL/s。入口流量不能重复作为测量值。测点必须按血管编号指定。

`--fit both` 同时估计 Rd 与 C，`--fit rd` 或 `--fit c` 只估计一个参数。`--bins` 指定正频率谐波数，默认 12，必须低于 Nyquist 频率。默认包含直流，`--ac` 去掉直流，可降低固定压力偏移的影响，也会丢失对电阻有用的信息。`--rho`、`--mu`、`--profile`、`--wall-time`、`--walls` 与[周期模型](valve-wall.md)含义相同。密度默认 1060 kg/m³，两个算例均用 1050。

### 输出和判定

先查看 `status.csv`。程序完成计算返回 0，即使证据不足。下游程序应检查状态和 `resolved_id`。以下各门槛属于研究用的判定规则，无法直接解释为置信度。

| 状态 | 条件（依次判断） |
|---|---|
| `no_signal` | 扣除入口流量变化影响后，按通道尺度归一的均方根小于 `--min-signal`，默认 1 |
| `poor_fit` | 最优相对残差超过 `--max-error`，默认 0.20 |
| `ambiguous` | 多个出口与最优残差相差不超过 `--tie`，默认绝对差 0.01，即一个百分点 |
| `ill_conditioned` | 对数参数雅可比的最小奇异值不大于最大奇异值和信号均方根中较大者的 10⁻⁶ 倍 |
| `boundary` | 最优倍率触及搜索边界，默认 `--lower .25 --upper 4`，区间必须包含 1 且下界为正 |
| `resolved` | 上述检查通过，按设定的模型和门槛只保留一个出口 |

- `ranking.csv` 按残差排序，列出各出口的 Rd、C、倍率、两项灵敏度、边界与近似并列标记。`no_signal` 时仅保留表头。
- `fit.csv` 给出所用频带内的观测差值、仅驱动变化产生的差值、完整预测差值和残差。未通过唯一性判定时，曲线仅用于检查数值排名第一的候选。`no_signal` 时不写此表。
- 只有 `resolved` 才写出 `estimated.csv` 和 `reflection.csv`。前者给出完整负载表，供 `eon-periodic`、`eon-track` 等以 `--resistance explicit` 复算。后者给出该出口每个正频率的复特征阻抗 Zc 和压力反射系数 Γ = (Zout − Zc)/(Zout + Zc) 的前值、估计后值及复数差。它描述局部负载，回到上游测点的波还受传播与沿途分叉影响。
- `report.md` 记录驱动周期、频带、模型参数、通道权重和门槛。C++ 入口见 [infer_outlet](../include/eonwave/inverse.hpp)。

## 反演原理

对基线状态 0、干预状态 1 的同步波形作离散 Fourier 变换。以 Q 表示已知入口流量，以 Y 表示某观测通道，H₀ 为基线模型中该通道对单位入口流量的复传递函数。每个频点上的目标与预测分别为

```text
d = Y₁ − Y₀ − H₀ (Q₁ − Q₀)
d_model = (H_trial − H₀) Q₁
Zout = Rp + Rd / (1 + iω Rd C)
```

用各通道 scale 归一化，直流权重为 1，正频率的平方项权重为 2，再对通道取平均。信号均方根为该范数下的 ‖d‖，相对残差为 ‖d_model − d‖ / ‖d‖。只有通道集合、频带与权重相同时，残差才适合直接用来比较候选。

[求解器](../src/inverse.cpp)使用线性 1D 传播和 0D 阻抗。只改变一个出口时，令 u = Ztrial/Zbase − 1。其他网络对该出口可等效为线性单端口，于是任一通道的变化满足 ΔH = A u/(1+B u)。对候选出口再作一次 Z = 2 Zbase 的辅助求解，得到 B = qbase/qdouble − 1（q 是该出口流量），A = (Hdouble − H₀)(1+B)。辅助求解将 Rp、Rd 加倍，C 减半，保持时间常数不变。实际反演只改变 Rd 和 C。

每个候选均先在倍率对数网格上搜索，再用解析导数和有界阻尼最小二乘细化。最终用完整管网求解核对最优残差。该优化不保证远离先验范围时仍找到正确解。相同或接近的频率响应、低激励、同步误差、几何误差和多处同时改变均会影响归因。若其他原因产生近似相同的波形，单出口假设仍可能给出错误位置。

## 原生 0D–1D 对照

[原生驱动](../native/nonlinear55.cpp)在 55 段非线性弹性有限体积管网接入 28 个 0D RCR。入口为[重建流量](../examples/alastruey2009/inflow.py)，平均 93 mL/s，每拍 1 s，密度 1050 kg/m³，流体黏度 0.004 Pa·s。两种状态分别计算 14 拍，取最后一拍的 1000 点。沿用 0.13 的基准状态，重新计算干预状态。设定第 47 号出口 Rd × 1.6、C × 0.7，其余负载与所有几何不变。反演只获得基线负载、入口流量和选中信号，没有预先指定 47 号出口。

| 网格 | 仅入口压力 | 增加第 42、43 段流量 | Rd 倍率 | C 倍率 | 三通道相对残差 |
|---|---|---|---:|---:|---:|
| 1871 单元，50 µs | 7 个近似并列 | 47 | 1.5795 | 0.6666 | 16.08% |
| 3703 单元，25 µs | 7 个近似并列 | 47 | 1.5796 | 0.6661 | 16.07% |

只用入口压力时，47、53 两支的对称性使其残差相同。两套网格中 25 号的残差最小，真正改变的 47 号排第 10，甚至没有进入默认的近似并列集合。模型不匹配时，缩小容差强行挑出第一名可能误判。增加两个分支流量后，位置在两套网格都得到区分。细网格的 Rd 和 C 分别比设定值低约 1.28% 和 4.85%。

[候选排名](../validation/inverse-ranking.csv) · [两套网格参数与误差](../validation/inverse-native.csv) · [细网格出口反射谱](../validation/inverse-reflection.csv)

### 未参与拟合的测点

固定粗网格反演的参数，不作二次调整，分别用线性周期模型和原生非线性管网重算。比较换负载前后的波形差值，均保留均值与前 12 个谐波，不做相位平移，分母为原生干预差值 L² 范数。

| 未参与拟合的通道 | 线性预测 | 非线性复算 |
|---|---:|---:|
| 第 44 段中点流量变化 | 19.29% | 7.26% |
| 第 47 段中点压力变化 | 25.79% | 6.42% |

非线性复算只在粗网格执行。两套模型共享几何和入口输入，验证反映同一模拟网络内的预测能力。尚未使用临床测量数据。[逐点结果](../validation/inverse-held.csv) · [误差表](../validation/inverse-replay.csv)

## 28 个出口逐一改变

另用线性周期模型逐一改变全部 28 个出口，每次只改变一个，倍率同上。壁时间常数统一取 2.5 ms，采样 128 Hz，保留均值与前 12 个谐波。输入与反演使用相同的模型方程，用于测试可区分性。加噪实验对前后两拍的每个观测样本分别加独立高斯噪声，标准差等于通道 scale。固定种子 17047，驱动无噪声。两种布局复用共同通道的同一噪声。

| 布局 | 无噪声正确定位 | 加噪声正确定位 |
|---|---:|---:|
| [入口压 + 第 42、43 段流量](../examples/alastruey2009/branch-sensors.csv) | 9 / 28 | 7 / 28 |
| [入口压 + 10 路流量](../examples/alastruey2009/distributed-sensors.csv) | 18 / 28 | 11 / 28 |

四组实验中其余情况均未输出唯一位置。加噪的十路流量布局中，9 例近似并列、6 例拟合不足、2 例低于分辨率。该结果只代表这次噪声实现和门槛，不能推断临床准确率。[逐例结果](../validation/inverse-sweep.csv)

## 重建结果

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j2
ctest --test-dir build -R inverse_outlet --output-on-failure
python3 tools/validate_inverse.py build/eon-infer build/eon-periodic results/inverse
python3 tools/plot_inverse.py results/inverse/figure.svg results/inverse
```

[验证脚本](../tools/validate_inverse.py)只依赖 Python 3 标准库。默认重算反演和线性预测，非线性部分读取已归档的原生观测和复算记录，并核对归档时采用的参数。若要从头产生非线性数据，按[原生构建说明](nonlinear.md)构建 `eon-wave-55`，在验证命令末尾添加 `--native build-native/eon-wave-55` 并选用新目录。也可使用[原生工作流](../.github/workflows/nonlinear55.yml)。绘图需要 Matplotlib 和中文字体。
