# 0D 狭窄损失与 1D 动脉波的双向耦合

[模型参数](../examples/jin2021/stenoses.csv) · [公开流量回放](../validation/stenosis-drive.csv) · [闭环算例](../validation/stenosis-loop.csv) · [自动复算](https://github.com/saitoasukakawaii/EONWaveAnalysis/actions/workflows/jin.yml)

![公开颈总动脉流量驱动的压降、55 段网络中的局部反射和上游后向波](../validation/stenosis.svg)

上排在已知近端流量时检验压降公式。下排让流量由心脏和动脉网络共同决定。两种实验的几何、边界条件和周期不同，压降不能直接互比。

## 闭环运行

在仓库根目录执行。所有输出目录都要使用新路径。

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j2
ctest --test-dir build --output-on-failure
g=examples/alastruey2009
d=results/stenosis55
build/eon-heart "$g/arteries.csv" "$g/loads.csv" examples/aramburu2024/heart.csv "$d" \
  --resistance total --steps 8570 --beats 20 --stride 10 --stenoses examples/jin2021/stenoses.csv
build/eon-wave "$d/tree.csv" "$d/signals.csv" "$d/waves" --rho 1060 --valve 0 --beat --events 0.02
```

--stenoses 读取下列表格。每个病变置于对应管段的近端，允许同一分叉的多条子支同时发生狭窄。指定内部位置时，先在该处将宿主管段分成两段，再将元件放在下游段入口。两段均需满足时延至少为两个时间步，末端负载跟随原远端。

| 字段 | 含义 |
|---|---|
| id | arteries.csv 的管段编号，同一管段最多一条 |
| length_m | 等效黏性长度，正值且不超过宿主管段长度 |
| area_loss | 面积减少比例 $s=1-A_s/A_0$，范围 $0\le s<1$。直径减少一半对应 0.75 |
| mu_pa_s | 动力黏度，单位 Pa·s，必须为正 |
| kt | 无量纲局部损失系数，非负。取 0 可单独检查黏性项 |

没有指定元件的管段仍为无黏弹性管。指定面积损失为零时保留长度对应的 Poiseuille 黏性压降。避免对同一段重复叠加相同摩擦。波速和参考面积取自 arteries.csv，狭窄元件不改变管段的传播速度、几何长度或储血量。周期频域求解器仍假定线性。

## 从经验系数到节点方程

[Jin 与 Alastruey（2021）](https://doi.org/10.1098/rsif.2020.0881) 的式 2.5–2.7 将损失写入 1D 动量方程的分布摩擦项。这里沿用 $K_v=32(L_s/D_0)(A_0/A_s)^2$ 与 $K_t=1.52$，另作集总近似。取圆形等面积端口、固定喉部面积、准稳态流量连续，以 $\rho U_0|U_0|$ 为有符号压力尺度，$U_0=Q/A_0$。用速度绝对值计算雷诺数，约去流量后得到

$$
\Delta P=P_u-P_d=aQ+bQ|Q|,\qquad
a=\frac{8\pi\mu L_s}{A_s^2},\qquad
b=\frac{\rho K_t}{2}\left(\frac{1}{A_s}-\frac{1}{A_0}\right)^2 .
$$

反向流动采用奇对称延拓，零流量无需计算雷诺数。局部耗散 $\Delta P Q=aQ^2+b|Q|^3\ge 0$。忽略病变内部的惯性、壁顺应性、压力恢复过程和附加传播相位。模型适用于研究等效损失对波传播的敏感性，尚未验证真实反流分离、完全闭塞或个体临床预测。

对于子支 $j$，$B_j$ 为返回节点的压力波，$Z_j=\rho c_j/A_j$。给定节点压力 $p$，令 $h_j=p-2B_j$、$r_j=Z_j+a_j$。用有理化二次根求流量

$$
Q_j=\frac{2h_j}{r_j+\sqrt{r_j^2+4b_j|h_j|}},\qquad
\frac{p-2F_p}{Z_p}+\sum_j Q_j=0 .
$$

$F_p$ 为母支到达节点的前向压力波。残差单调递增，零点位于所有零流量压力之间。使用有界 Newton 迭代，越界时二分。子支发送的前向波为 $B_j+Z_j Q_j$。若元件位于唯一入口，心脏迭代直接使用 $P_{ao}=P_{base}+Z_1Q_{ao}+\Delta P(Q_{ao})$。模型实现见 [stenosis.cpp](../src/stenosis.cpp)、[transient.cpp](../src/transient.cpp) 和 [heart.cpp](../src/heart.cpp)。

## 结果解释

stenoses.csv 包含最后一拍每个时间步、每个元件的时间、管段 ID、上下游压力、流量、压降、耗散功率、微分阻力及微分反射与透射系数，均为 SI。对两侧阻抗均为 $Z_c$ 的孤立元件，在瞬时流量处线性化，有

$$
R_d=a+2b|Q|,\qquad \Gamma=\frac{R_d}{2Z_c+R_d},\qquad T=1-\Gamma .
$$

这里 $T$ 是串联损失两侧的压力透射系数。分叉、其他反射源和远端负载都会改变实际波形。tree.csv 仅描述管段和传播距离，基于静态几何的反射溯源不会自动计入这些非线性元件。若入口有元件，根部前后向能量按首段阻抗等效分解。请结合 stenosis_parameters.csv 使用。

[心脏与 55 段动脉基线](heart.md) 中，在第 5 段近端放置 48 mm 等效损失，保持所有心脏、波速和末端参数不变。表中取第 20 拍。BCW 为母支第 3 段中点最强后向压缩波的有符号峰值。

| 面积损失 | 5 段平均流量 mL/s | 平均压降 mmHg | 每拍耗散 mJ | 最大 $\Gamma$ | 3 段 BCW kW·m⁻²·s⁻² |
|---|---:|---:|---:|---:|---:|
| 0% | 1.605 | 0.031 | 0.137 | 0.010 | −155.91 |
| 50% | 1.601 | 0.268 | 0.817 | 0.111 | −122.54 |
| 75% | 1.583 | 1.298 | 2.430 | 0.398 | −75.54 |
| 80% | 1.572 | 1.906 | 2.921 | 0.497 | −74.85 |

局部反射增强的同时，上游最强 BCW 的绝对值下降。单独使用该峰值推断狭窄程度会受到网络中其他返回波叠加的影响。

- 默认每拍 0.857 s，积分步长 100 μs，元件输出 10 kHz。管段中点同步抽取到 1 kHz，无滤波，高频可能混叠。波速沿用 Alastruey 等 2009 年表 1。分数延迟插值和一阶时间积分会引入相位和幅值误差。
- 75% 算例将步长减至 50 μs，中点输出仍为 1 kHz。按细步长值归一化，平均压降相差 0.036%，每拍耗散相差 0.092%。第 5 段中点流量基频相位相差约 0.0018°，采用整拍矩形窗和负指数 DFT、以心动周期起点为零相位。这只衡量步长敏感性。
- 六次闭环计算的最大拍末容积误差小于 $7.2\times10^{-8}$ mL。逐步核对上下游压差与功率损失。无元件基线没有局部反流测点，reverse_ml 留空。解析测试另核对单次脉冲的分叉流量和反射返回波。

## 公开数据回放

```bash
python3 -m pip install openpyxl==3.1.5 matplotlib
python3 tools/jin_data.py build/reference
python3 tools/validate_jin.py build/eon-lesion build/reference results/jin
python3 tools/validate_stenosis.py build/eon-lesion build/eon-heart build/eon-wave results/jin results/study
python3 tools/plot_stenosis.py results/study results/stenosis.svg
build/eon-lesion "results/jin/cca/Stenosis_75%_Ls48/with/reference.csv" results/local \
  --area 2.8274333882308137e-5 --rho 1060 --stenosis 0.048 0.75 0.004 1.52
```

--stenosis 依次接收长度、面积减少比例、动力黏度、$K_t$。stenosis.csv 分开记录黏性、二次损失、总压降、输入数据中的近远端压差和局部耗散。若另传 --reference，局部公式仍使用第一个输入文件的近端流量。

[数据来源及授权](lesion.md) 为 Jin 与 Alastruey（2021）补充材料，CC BY 4.0。取 11 组颈总动脉算例，参考半径假设 3 mm，密度 1060 kg/m³，黏度 0.004 Pa·s。每组按 110 个共同时间戳对齐，100 Hz，未滤波、移相或拟合。分别用作者公开的 3D 和未修正 1D 近端流量驱动，统一对照 3D 近远端压差。RMSE 是瞬时压降的均方根误差，单位 mmHg。

75%、48 mm、Re 345 时，3D 平均压降 8.711 mmHg。输入 3D 流量得 8.092 mmHg，瞬时 RMSE 1.611 mmHg。输入未修正 1D 流量得 8.097 mmHg，瞬时 RMSE 1.503 mmHg。11 组 3D 流量驱动结果均低估平均压降，等权平均偏差 −1.326 mmHg。Re 549 时低估 4.123 mmHg。上述比较仅检验给定流量时的局部损失近似，尚未独立预测原文的压力与流量波形。
