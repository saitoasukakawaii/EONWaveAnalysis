# 55 段动脉的整周期、启动与停流

增加 `--area` 后，`full.csv` 与 `matched.csv` 同步输出线性管壁的瞬时面积。详见[面积基准、黏弹性相位与局部波速](local-speed.md)。

依据 [Alastruey 等（2009），第 2–3 节](https://doi.org/10.1007/s10665-009-9275-1) 实现。可对照[原文](https://kparker.bg-research.cc.ic.ac.uk/wave_intensity_web/pubs/Alastruey_JEngMath_2009.pdf)的图 1、图 3–5、表 1–2 和式 4–5、17–19、24。求解器位于 EONWaveAnalysis，使用线性 1D 血管与 0D RCR 负载。原有的 [EONCardio1D 非线性有限体积对照](tracking.md) 单独保留。

![整周期的导管和外周分量、启动和停止射血](../validation/periodic55.svg)

## 复算本页

默认构建仅依赖 C++20。验证脚本使用 Python 3 标准库，最后一步绘图需要 Matplotlib。使用尚不存在的输出目录。完整验证约写入 165 MiB。

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j2
ctest --test-dir build --output-on-failure
python3 tools/validate_55.py build/eon-periodic build/eon-wave results/periodic
python3 tools/plot_periodic.py results/periodic results/periodic/figure.svg
```

[数值汇总](../validation/periodic55.json) · [独立校验](../tools/validate_55.py) · [自动化结果与原始 CSV](https://github.com/saitoasukakawaii/EONWaveAnalysis/actions/workflows/periodic.yml)

## 输入与假设

- [几何](../examples/alastruey2009/arteries.csv)沿用追踪器的表头。每条边为等截面血管，须按父先子后排列，单入口、连通、无环。波速取表 1。端点追踪系数只接受空值或零。求解时端点由负载表决定。节点满足压力连续、流量守恒。
- [末端参数](../examples/alastruey2009/loads.csv)按表 2 的倍率换算到 SI，列为 `id,r_pa_s_m3,c_m3_pa`。每个出口一行。近端电阻 Rp = ρc/A。命令行必须声明 R 的含义，`--resistance total` 取 Rd = R − Rp，`--resistance distal` 取 Rd = R。两种模式都要求 Rd 与 C 为正。28 个出口共用流出压，本例为 0 Pa。
- [入口](../examples/alastruey2009/inflow.py)是按图 1b 重建的解析近似。以 500 mL/s 正弦脉冲在 0.15 s 达峰，0.30 s 过零，延续至约 −100 mL/s，随后线性回到 0.35 s 的零流量，此后至 1 s 保持为零。对离散均值归一至 93 mL/s。作者逐点数据未取得，波形重建误差未知。可替换为实测的 `t,q_m3_s` 两列 CSV，单位为秒和 m³/s，等间隔，取一个半开周期。
- 原文的数值算例采用无黏性线性方程。基准算例取 ρ = 1050 kg/m³，μ = 0。独立黏性对照使用 μ = 0.004 Pa s、速度剖面指数 γ = 9。该阻力项为准稳态摩擦，不包含频率相关壁面剪切和黏弹性壁。

## 单独调用

```bash
d=examples/alastruey2009
python3 "$d/inflow.py" > build/q.csv
build/eon-periodic "$d/arteries.csv" "$d/loads.csv" build/q.csv results/run55 \
  --rho 1050 --resistance total --bins 120 --cycles 10 --substeps 16
build/eon-wave results/run55/tree.csv results/run55/full.csv results/paired \
  --rho 1050 --matched results/run55/matched.csv 0 --history 1.2743357241394193 0
build/eon-wave results/run55/tree.csv results/run55/driven.csv results/stopped \
  --rho 1050 --distributed results/run55/terminal.csv 9.595031048688808e-9 0
```

后两条命令的常数来自本例的 `parameters.csv`。修改输入后应使用新计算的 tau_s、ct、pout_pa。黏性对照使用 `--mu .004 --profile 9` 并省略 `--cycles` 与 `--substeps`。

| 文件 | 用途 |
|---|---|
| tree.csv | 每段拆成两个半段，m27 是第 27 段中点，d27 是其远端。root 是实际入口 |
| full.csv、matched.csv | 同一频带、同一入口的 RCR 解和纯 Zc 电阻解。均为一个周期。黏性模式下纯电阻无法精确吸收所有谐波 |
| harmonics.csv | 中点及远端的复压力、复流量、入口阻抗。id 为原始边号或 root |
| parameters.csv、rcr.csv、report.md | 电阻解释、逐端参数、参考顺应性、采样、谐波及相位假设 |
| startup.csv | 逐拍平均压、末采样点压力、平均流量，供检查启动收敛 |
| driven.csv、arrest.csv | 从同一求解状态继续一拍或暂停两拍的入口与各中点波形 |
| terminal.csv | 正常及停流两拍的末端流量，可直接传入 --distributed |

## 两条求解路径

[频域解](../src/periodic.cpp)对入口做矩形窗 DFT。以正指数合成，保留 DC 和指定的正频率，排除奈奎斯特频率。各均匀管段取单位长度的 R = 2π(γ+2)μ/A²、L = ρ/A、C = A/(ρc²)。传播常数为 √((R+iωL)iωC)，负载为 Rp + Rd/(1+iωRdC)。先从叶节点回代入口阻抗，再由入口流量向下游恢复压力和流量。DC 单独按串并联阻力处理。模型阻抗在缺少对应激励时也可计算。谐波截断可能引入振铃，保留的频率没有额外滤波相移。

[时域解](../src/transient.cpp)从静息出发，在无黏性管段内沿两族特征线传播压力增量。各端存储前、后向历史。分数时延和入口均使用线性插值，会有频率相关的数值耗散和相位误差。内部步长不得超过最短传播时间的一半。末端 Rp = Zc 时，给定到达的前向压力 F，电容压力满足一阶常微分方程，平衡值为 2RdF/(Rd+2Zc)，时间常数为 2ZcRdC/(Rd+2Zc)，返回压力为电容压力的一半。各量相对流出压。每步按线性变化的 F 解析积分。停止供流前复制全部特征线和电容状态，两个分支共用同一起点。首样本流量须为零。

本例每拍 1000 点，保留 120 个正频率。时域内部步长 62.5 μs，推进 10 拍后对比第 11 拍与频域周期解。时域解直接使用输入采样，因此相对 L2 差异也包含谐波截断、插值及尚未衰减的启动成分。两者共用几何、波速和末端参数。此比较不等于和原文逐点数据的误差。

## 对照结果及边界

| 设定 | 入口平均压 kPa | 27 段中点峰压 kPa | 27 段峰值流量 mL/s | 参考 RT CT，s |
|---|---:|---:|---:|---:|
| 表中 R 作总电阻，无黏性 | 12.352 | 17.127 | 280.660 | 1.274 |
| 表中 R 作远端电阻，无黏性 | 14.914 | 19.619 | 282.438 | 1.560 |
| 表中 R 作总电阻，有黏性 | 13.642 | 18.667 | 268.447 | 1.274 |

原文报告约 12.5 kPa 和 1.3 s。若直接将表 2 的 R 代入式 18 的远端电阻位置，计算值偏高。以总电阻解释时，两项相对差分别为 −1.19% 与 −1.97%，因此本页将它列为基准，同时保留另一种解释。未调整单个出口参数来拟合论文波形。参考 RT CT 为忽略管内黏性损失的约化值。

- 第 27 段中点的压力和流量峰值分别出现在 251 ms、211 ms，最低流量 −35.75 mL/s。导管峰压 8.014 kPa，外周流量最低 −120.79 mL/s。图 3 只用于核对峰谷范围。
- 第 27 段中点的时频相对 L2 差异分别为压力 0.0203%、流量 0.0468%。入口和 55 个中点中最大差异分别为第 17 段压力 0.0319%、第 5 段流量 0.3222%。
- 第 10 拍结束后暂停射血。两拍内约化历史压力与一维入口压力的最大绝对差为 115.47 Pa。约化模型忽略管内流动惯性，故该差异包含模型偏差。

本例是依据文献参数的线性模型复算，未进行患者数据验证。与原文的时域离散格式也不同。
