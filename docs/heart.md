# 动态心脏与动脉波的双向耦合

`eon-heart` 求解心房、心室、房室瓣、主动脉瓣、1D 动脉树、RCR 出口和公共静脉回流。主动脉流量由心室压力、瓣膜状态与从外周返回的波共同决定。若要施加已知流量，可继续使用 [eon-periodic](periodic.md)。

![三种工况下的心室压力容积环、主动脉流量、基线瓣膜开度和波强](../validation/heart55.svg)

## 依据与范围

- 心脏取自 [Aramburu、Ruijsink、Chabiniok、Pushparajah 和 Alastruey（2024）](https://pmc.ncbi.nlm.nih.gov/articles/PMC11089314/)第 2.2.1 节式 1–16 及表 2。引用的是单心房、单心室、双动态瓣膜子模型。周期 0.857 s，血液密度 1060 kg/m³。录入参数见 [heart.csv](../examples/aramburu2024/heart.csv)。
- 系统动脉使用 [Alastruey 等（2009）](https://doi.org/10.1007/s10665-009-9275-1)的 [55 段几何与波速](../examples/alastruey2009/arteries.csv)和 [28 个出口](../examples/alastruey2009/loads.csv)，取总阻力解释。当前时域网络采用无黏流体、线性弹性壁和连续压力分支，未使用周期求解器的黏弹性壁。
- 采用一个公共静脉顺应性和一个回流电阻代替上下体静脉、腔肺连接和肺循环。回流电阻 0.05 mmHg·s/mL、静脉顺应性 25 mL/mmHg，初始房室容积分别为 40、115 mL，初始静脉和动脉压分别为 12、70 mmHg。以上六项为本算例设定。起始时两瓣关闭，流量为零，管段和末端电容取同一动脉压。
- 这是跨文献组合的数值验证，未复现 Fontan 患者的血管拓扑、总血容量和临床波形。压力及流量不可直接用于个体判断。

## 运行

在仓库根目录执行。命令行需要一个新目录，图和负载文件沿用 [周期求解器](periodic.md) 的格式。心脏参数文件按键名后缀使用 mmHg、mL、cm、s，内部统一换算为 SI，1 mmHg 取 133.322387415 Pa。时间常数及起始相位采用周期的比例。重复、缺失及未知键都会报错。

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j2
ctest --test-dir build --output-on-failure
g=examples/alastruey2009
d=results/loop
build/eon-heart "$g/arteries.csv" "$g/loads.csv" examples/aramburu2024/heart.csv "$d" \
  --resistance total --beats 20 --steps 8570 --stride 10
build/eon-wave "$d/tree.csv" "$d/signals.csv" "$d/waves" \
  --rho 1060 --valve 0 --beat --events 0.02
```

`--resistance total` 将每行的阻力减去局部 $Z_0$ 得到 $R_d$，`distal` 直接给出 $R_d$。两种方式均设置 $R_p=Z_0$。C++ [CardiacLoop](../include/eonwave/heart.hpp) 的 `step()` 每次推进一个时间步，首次返回相位 0。可用 `arterial_sample()` 提取同一步的入口、管段中点及末端流量，用 `volume_error_m3()` 重算血容量差值。入口压力基准与其他压力一致。

| 输出 | 内容 |
|---|---|
| `heart.csv` | 最后一拍的每个时间步，含两腔弹性、容积、压力、瓣口流量、开度、回流和迭代次数 |
| `signals.csv` | 最后一拍同步的根节点与各管段中点 P、Q，可直接传给波分析 |
| `beats.csv` | 各拍净搏出量、反流体积、心输出量、压力、功、血容量偏差及相邻两拍的最大逐相位差 |
| `tree.csv`、`rcr.csv`、`parameters.csv` | 波速来源与几何、各出口实际负载、输入心脏参数 |
| `waves/events.csv`、`waves/valve.csv` | 经第二条命令生成的方向事件及[入口有效反射](valve-wall.md) |

`xi_ao` 是瓣膜开度，`rv` 是有效压力比，两者不能互换。每个心动周期取左闭右开区间。默认 20 拍、每拍 8570 步、输出步幅 1。示例以 100 μs 步长求解，步幅 10 将动脉输出降至 1 kHz，无平滑和抗混叠滤波。研究高频响应时建议取步幅 1。必须满足每段传播时间至少为两个时间步。分数时延插值和一阶积分引入相位及幅值误差。按指定拍数结束，周期稳定性需检查 `beats.csv`。

## 方程和离散

心腔压力和容积满足

$$
P=E(t)(V-V_0)(1-K_s Q_{out}),\qquad \dot V=Q_{in}-Q_{out}.
$$

双 Hill 函数在平移后的周期内计算，通过求连续相位的极值点归一化。对于有向压差 $\Delta P=P_{up}-P_{down}$，有效面积 $A=A_{ann}\xi$，瓣膜运动和流量满足

$$
\dot\xi=K_{vo}(1-\xi)\max(\Delta P,0)+K_{vc}\xi\min(\Delta P,0),
\qquad \dot Q=\frac{A\Delta P}{\rho l}-\frac{Q|Q|}{2l A}.
$$

在步末压差下指数更新开度，后向 Euler 离散流量并求带符号二次方程的稳定根。完全关闭时流量取零。允许惯性引起的短暂反向流动。两腔和两个瓣膜使用同一步末状态迭代，三个流量的最大更新量须小于 $10^{-15}$ m³/s，64 次内未收敛会报错。

入口满足 $P_{ao}=P_{init}+2p_b+Z_0 Q_{ao}$，其中 $p_b$ 是相对于初始动脉压力的返回波。末端和静脉同时满足

$$
C_i\dot P_i=Q_i-(P_i-P_{ven})/R_{d,i},\qquad
C_{ven}\dot P_{ven}=\sum_i (P_i-P_{ven})/R_{d,i}-Q_{return},\qquad
Q_{return}=(P_{ven}-P_A)/R_{return}.
$$

[特征线实现](../src/transient.cpp) 将各出口隐式消元得到公共静脉压力与回流量的线性关系。心脏迭代收敛后才写入传播历史。原有指定流量计算仍保留固定下游压力与指数积分。每拍直接从双向延迟缓冲区、RCR 电容、心腔容积和静脉压力重建储血量，比较其相对初始值的变化。分数延迟按最旧样本所占的时间比例加权。

心室外功按 $-\int P_V\,dV_V$ 计算，主动脉功为 $\int P_{ao}Q_{ao}\,dt$。方向能量按同一零压基准下 $\int p_f^2/Z_0\,dt$ 和 $-\int p_b^2/Z_0\,dt$ 分解。两者相加为主动脉功，各分量依赖压力基准。波强事件由压力、速度增量计算，不与上述功混用。

## 复算与结果

```bash
python3 tools/validate_heart.py build/eon-heart build/eon-wave results/heart55
python3 tools/plot_heart.py results/heart55 results/heart55/figure.svg
```

验证脚本只用 Python 3 标准库。绘图另需 Matplotlib。[完整指标](../validation/heart55.json) · [工作流及原始 CSV](https://github.com/saitoasukakawaii/EONWaveAnalysis/actions/workflows/heart.yml)

| 第 20 拍 | 基线 | 所有末端 Rd 增加 30% | 心室 Emax 降低 25% |
|---|---:|---:|---:|
| 净搏出量（mL） | 71.98 | 65.52 | 65.95 |
| 心输出量（L/min） | 5.04 | 4.59 | 4.62 |
| 主动脉平均压力（mmHg） | 95.31 | 104.89 | 88.17 |
| 心室外功（J） | 1.087 | 1.050 | 0.887 |
| 主动脉功（J） | 1.001 | 0.988 | 0.843 |
| 前向压缩波峰值（kW m⁻² s⁻²） | 656.33 | 568.05 | 422.44 |
| 后向压缩波峰值（kW m⁻² s⁻²） | −106.43 | −91.47 | −74.12 |

基线前向压缩波、后向压缩波及最强前向膨胀波的峰时分别为 103、181、295 ms。事件阈值为各站最大方向波强绝对值的 2%。两种扰动都降低搏出量，主动脉平均压力变化方向相反。后向波绝对幅值同时受入射波与负载影响，不能单凭峰值判断反射增强。

[独立单管测试](../tests/heart.py) 通过整数时延和独立的二阶线性方程组重建返回波和两电容压力，并代入原始瓣口方程、检查静止平衡。[全网验证](../tools/validate_heart.py) 另用压力容积多边形积分复核心室外功，并检查能量分解、血容量和拍间变化。相对 50 μs 数值参考，100 μs 下根部压力和流量的相对二范数差异为 0.00414% 和 0.03769%。这是同一模型的时间细化比较，不提供实测误差界。
