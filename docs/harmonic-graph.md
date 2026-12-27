# 有环频域网络与变径段

[整拍体积、逐步时间积分与非线性孔口](graph-cycle.md) · [双腔位置分辨率](paired.md) · [导管压差验证](tbadflow.md)

[九段实际变径的非线性对照](graph9.md) · [稳态几何修正](mean-wall.md) · [硅胶管网实测对照](boileau37.md)

`include/eonwave/graph.hpp` 提供 `solve_graph`。每次调用求一个频率，复数约定 exp(+iωt)，所有输入量用 SI。节点注入为正，终端向外为正，管段首尾流量都按 start 到 end 为正。出口负载的参考压力为零。非零公共参考压可在求解后统一加到直流压力上。

## 命令行与有环示例

`eon-graph` 可从 CSV 批量求多个频率，不要求树状拓扑或父先子后排序。[示例](../examples/graph)为两个平行腔道，首尾有流体开口，中间是不可渗透的柔性膜片。尺寸和阻抗为合成参数。

```sh
cmake -S . -B build -DBUILD_TESTING=ON -DCMAKE_BUILD_TYPE=Release
cmake --build build --target eon-graph
d=examples/graph
build/eon-graph "$d/segments.csv" "$d/loads.csv" "$d/sources.csv" results/graph \
  --links "$d/links.csv" --rho 1060 --mu .0035 --profile womersley
```

| 输入 | 约定 |
|---|---|
| [segments.csv](../examples/graph/segments.csv) | 每行一条有向管段。长度 m，两个端点的面积 m²、波速 m/s，切片数 1–65536，壁时间常数 s，geometry 指定插值。也支持[原常截面格式](../tests/graph9/arteries.csv)，其中 r_from 和 r_to 必须为空或零。两种格式均可在末尾附加一列 `rectangular_aspect` |
| [loads.csv](../examples/graph/loads.csv) | 每行一个 RCR，id 指**终端节点**，电阻 Pa·s/m³、顺应性 m³/Pa。每节点最多一个负载 |
| [sources.csv](../examples/graph/sources.csv) | `hz,node,q_re,q_im`。每个非负频率可同时指定多个节点的复流量 m³/s，同频未列节点的注入为零。直流须为实数。频率与节点的组合不能重复 |
| [links.csv](../examples/graph/links.csv) | 可选。电阻 Pa·s/m³、惯性 Pa·s²/m³、膜片顺应性 m³/Pa。电阻为零时关闭流体开口，惯性也必须为零，此时仅有储容 |

默认密度 1060 kg/m³、动力黏度 0、速度剖面指数 9。`--reference` 仅指定数值缩放所用的阻抗，默认 10⁸ Pa·s/m³。标签由英文字母、数字、下划线和短横线组成。管段与链接共用一套边标签。程序先检查并求解所有频率，再创建新输出目录。

输出 `nodes.csv` 给出节点压力、注入流量及功率，`segments.csv` 给出两端流量，`terminals.csv` 给出流入各末端的流量。`links.csv` 的 `exchange` 是流体交换，`storage` 是位移率。示例中 `septum` 在 1 Hz 有非零位移率，交换严格为零。`balance.csv` 同时记录原方程残差、最大节点流量失衡和各项功率收支。

## 矩形通道

截面长边除以短边记为 $\lambda$。`Taper::rectangular_aspect` 和 CSV 末列 `rectangular_aspect` 缺省或取 0 时保留圆管模型，$\lambda\ge1$ 时对该段采用矩形截面阻抗，覆盖全局的速度剖面选择。黏度仍由 `--mu` 指定。示例中两端均为 6 mm × 10 mm，截面积 60 mm²。

```csv
id,from,to,length_m,area_in_m2,c_in_m_s,area_out_m2,c_out_m_s,slices,wall_time_s,geometry,rectangular_aspect
duct,i,o,.052,6e-5,10,6e-5,10,1,0,linear_area,1.666666666666667
```

[Morris 与 Forster（2004）](https://doi.org/10.1007/s00348-003-0776-9)研究了圆管、狭缝和矩形管的振荡流阻抗。[论文表 2 和式 24–28](https://faculty.washington.edu/forster/forsterpubs/morris04a.pdf#page=4)提供无量纲频率和充分发展流的参照。这里直接解轴向线性动量方程，四壁无滑移。设短边为 $2a$，长边为 $2b$，$A=4ab$，$x=s\rho a^2/\mu$，$p_n=(n+\tfrac12)\pi$，$z_n=\sqrt{p_n^2+x}$。在短边方向展开余弦级数，长边方向逐模态解常微分方程，得无量纲平均速度响应

$$
D(x)=\sum_{n=0}^\infty\frac{2}{p_n^2 z_n^2}
\left[1-\frac{\tanh(\lambda z_n)}{\lambda z_n}\right],
\qquad Z'=\frac{\mu}{a^2 A D(x)}.
$$

[实现](../src/rectangular.cpp)将狭缝项求和成 $(1-\tanh\sqrt{x}/\sqrt{x})/x$，在零频附近用连分式，极限为 $1/3$。侧壁修正逐项求前 24 项，再用中点 Euler–Maclaurin 公式计入尾项。无黏性极限只保留 $\rho s/A$。变径时固定宽高比，几何插值使用等面积半径。管壁的波速和黏弹性仍由输入指定。此一维近似没有求解矩形壁的三维变形、入口发展段或局部射流，也不能用圆管壁剪切公式给出四壁的应力分布。

| $\lambda$ | 1 | 2 | 4 | 8 | 16 | 128 | 1024 |
|---|---:|---:|---:|---:|---:|---:|---:|
| $1/D(0)$，对照论文表 2 | 7.1135 | 4.3729 | 3.5611 | 3.2566 | 3.1230 | 3.0148 | 3.0018 |

[独立测试](../tests/rectangular.cpp)同时在两个方向展开余弦基，直接求 $384^2$ 个模态。每项为 $4/[p_i^2p_j^2(x+p_i^2+p_j^2/\lambda^2)]$。由 $\operatorname{Re}x\ge0$ 和 $\sum 2/p_i^2=1$，截断两条带的总误差至多 $2(1+\lambda^2)/(3\pi^4(384-1/2)^3)$。另外检查高频边界层极限、共轭对称性、单位缩放和直流功率。见 [C++ 公共接口](../include/eonwave/impedance.hpp)。

## 线性图的功率核算

输入为归一化双边 Fourier 系数。令 $x(t)=x_0+2\operatorname{Re}\sum_{k>0}\hat x_k e^{i\omega_k t}$，例如 $a\cos(\omega t)$ 的正频率系数为 $a/2$。采用[压力与流量的谐波功率](https://pmc.ncbi.nlm.nih.gov/articles/PMC3593606/)定义。令 $w=1$（直流）或 $w=2$（正频率，计入负频率共轭项），则

$$
\mathcal P(P,Q)=w\,\operatorname{Re}(\hat P\,\overline{\hat Q}),\quad
D_{\rm tube}=\mathcal P(P_a,Q_a)-\mathcal P(P_b,Q_b),\quad
D_{\rm link}=wR|\hat Q_{\rm exchange}|^2,\quad
D_{\rm RCR}=w\operatorname{Re}(Z_{\rm RCR})|\hat Q_{\rm out}|^2 .
$$

`GraphResponse::power` 和 CSV 均按 W 报告。节点输入可以为负，表示该激励端吸收功率。理想惯性和膜片顺应性在周期内不消耗净功。总残差为各节点输入之和减去所有管段、链接和 RCR 的损耗。无损段可能有舍入量级的负值，程序不截成零。示例四个频率的最大绝对功率残差约 $1.1\times10^{-16}$ W。[测试](../tests/graph_cli.py)另用近端及远端电阻的两项功率复核 RCR 输出，并检验双入口桥路。功率守恒只能检验本模型的收支一致性。

## 离散

`Taper::profile` 选择每一切片中点的几何。令 $u=x/L$。`linear_area`（默认）线性插值面积，`linear_radius` 线性插值半径，`exponential_radius` 取 $r_0(r_L/r_0)^u$。以上三种均对端点波速线性插值。`power_law_wall` 线性插值半径并按 $\log r$ 线性插值 $\log c$，对应 $Eh\propto r^\alpha$ 的管壁分布。此模式下相同端点半径必须对应相同波速。

每单位长度的惯性 L = ρ/A，容性 C = A/(ρc²)，固定剖面阻力 R = 2π(γ+2)μ/A²。`Graph::friction = Friction::womersley` 时采用[非定常纵向阻抗](womersley.md)。Kelvin–Voigt 时间常数 τ 通过并联导纳 iωC/(1+iωτ) 进入。以实数参考阻抗 Z 作为纯数值比例，把每片写成左右两端的散射关系。只使用衰减指数和串接时的内部波消元，避免高衰减下的增长指数。直流单独累加串联阻力。切片数控制变径近似精度，单片只表示中点的均匀管。

对每个有向段保留两端流量，公共压力只保留一份。节点平衡、两端波关系和 RCR 组装为复数线性系统。链接的流体交换为 Δp/(R+iωL)，膜片位移率为 iωCΔp。无流体开口的膜片只提供后一项。输出分别给出流体交换和储容，不能把膜片运动作为混合流量。

实现使用带行缩放和部分选主元的稠密参考解，最多 1024 个未知量。返回原方程的相对残差及逐节点的最大体积流量偏差。无约束节点、重复标签、负阻力、退化无阻循环等组合拒绝求解。单频解适用于小扰动分析，不含几何非线性或血栓动力学。整拍解可选择[二次孔口损失及 BE、BDF2 时间算子](graph-cycle.md)。

## 验证

```bash
cmake -S . -B build -DBUILD_TESTING=ON -DCMAKE_BUILD_TYPE=Release
cmake --build build --target graph-tests graph-time-tests harmonic-cycle-tests orifice-tests rectangular-tests taper-tests eon-graph
ctest --test-dir build -R '^(harmonic_graph|graph_cli|graph_steps|rectangular_duct|opening_)' --output-on-failure -V
```

在 `55009427badfe66542d5f8749437085d5301b8c0` 加本地改动上，常截面树对照已有递推实现，覆盖直流、三个谐波、黏性与壁黏弹性以及三种数值阻抗。独立桥路的两支总流入为 23/44，跨桥为 1/11，分流比为 4/23。变径直流阻力与解析积分比较，切片数从 8 到 128 逐级加倍，要求每次误差小于上次的 26%。另验反转方向、长衰减段、共享膜片与奇异输入。另有两项时域交叉检查。

跨仓双腔算例同样采用这套频域解。一维与三维预测的假腔出口量接近，部分破口的净流向不同。终端吻合不能作为局部流动验证。详细分腔账及模型参数见配套工作区 results/tbad/report.md。

## 变径颈动脉的解析基准

[Wu 与 Zhu，JFM，2023](https://doi.org/10.1017/jfm.2023.996)及[作者手稿](https://arxiv.org/abs/2311.14345)的表 1、图 6 和式 3、6、19、27 提供了线性半径、变壁刚度及 RCR 负载的解析对照。原始常壁刚度的锥形管解可参考 [Papadakis（2011）](https://www.cambridge.org/core/journals/journal-of-fluid-mechanics/article/abs/new-analytic-solutions-for-wave-propagation-in-flexible-tapered-vessels-with-reference-to-mammalian-arteries/259EFAE10C1474908CDC5CB16F358551)。

取长 0.126 m，半径由 0.004 m 线性减至 0.002 m，密度 1060 kg/m³，周期 1.1 s。按图 6 保持入口刚度一致，$Eh=237.6(r/r_0)^\alpha$ N/m，$c=\sqrt{2Eh/(3\rho r)}$。表 1 的 RCR 换算为 $R_1=6.8548\times10^8$、$R_2=1.433\times10^9$ Pa·s/m³，$C=1.7529\times10^{-10}$ m³/Pa。按式 6 忽略流体黏性、对流及壁黏性。只比较 20 个正谐波的传递量，无需假定原文入口的逐点波形。原文对直流使用的非线性修正、三维计算和实验均未在此比较。

消去流量可得 $(r^2 P')'+(\omega r/c)^2P=0$。取 $\nu=1/(3-\alpha)$，$\xi=2\nu\omega r/(|r'|c)$，两支基为 $J_\nu(\xi)/\sqrt r$ 和 $Y_\nu(\xi)/\sqrt r$，$Q=-\pi r^2 P'/(i\omega\rho)$。[生成脚本](../tools/reference_taper.py)从末端 RCR 反推入口，并用独立的 DOP853 积分复核后才写入[参考值](../examples/wuzhu2023/carotid.csv)。[C++ 回归](../tests/taper.cpp)只读取参考表，重建该表需要 SciPy 和 NumPy。

```sh
python3 tools/reference_taper.py build/carotid.csv
build/taper-tests build/carotid.csv > build/taper.csv
```

下表为 256 片下 20 个谐波中最大的 $|H_{\rm graph}/H_{\rm ref}-1|$，包括幅值与相位。每次将切片数从 8 起加倍，要求两列误差均小于前一轮的 27%。另查管段反向不变性、无损管的有功收支和锥形管的 Poiseuille 直流积分。[逐级结果及插值对照](../validation/taper.csv)

| 刚度指数 α | 入口阻抗 | 出入口流量比 |
|---:|---:|---:|
| 0 | 0.001709% | 0.000683% |
| 1 | 0.001913% | 0.000708% |
| 2 | 0.001626% | 0.000890% |

α = 1 时波速恒定，`linear_radius` 与 `power_law_wall` 一致。同一组端点改用 `linear_area` 后，入口阻抗相对原锥形管解最多相差 19.97%。面积线性和半径线性描述不同的内腔，增加切片数不能消除这个差异。

## 9 段与 55 段的时域交叉检查

[程序](../tests/graph_time.cpp)使用独立的 CharacteristicTree 特征线时域实现。输入周期为 0.8 s，包含直流及第 1、3、7 谐波。频域网络把每根管分成两半，从中点读取压力和流量。时域直接在同一位置取样。出口比较每个 RCR 入口的流量。压力含根部，流量误差排除已指定的入口。以下为各测点和整拍共同计算的相对 L² 误差。

[9 段输入](../tests/graph9)由 EONCardio1D 在 fcc798a4 的 input/jcjWK9/jcjWK9.yaml 投影而来。沿半径线性变化的每段以等体积常截面代替，面积为 π(a²+ab+b²)/3。保留 5 个出口的总阻力和容性，密度为 1060 kg/m³，统一取测试波速 5 m/s。跨仓脚本 scripts/check-wave-input.py 可逐行核对。[55 段输入](../examples/alastruey2009/arteries.csv)配套 28 个[出口](../examples/alastruey2009/loads.csv)，使用各段给定波速与 1050 kg/m³。两例均取无黏流体及特征阻抗作为近端阻力。

| 段数 | Δt (ms) | 压力 | 中点流量 | 出口流量 |
|---:|---:|---:|---:|---:|
| 9 | 0.5 | 2.39e-5 | 2.62e-4 | 3.76e-5 |
| 9 | 0.25 | 5.77e-6 | 6.54e-5 | 9.45e-6 |
| 9 | 0.125 | 1.44e-6 | 1.64e-5 | 2.37e-6 |
| 55 | 0.5 | 6.58e-6 | 3.53e-5 | 3.25e-5 |
| 55 | 0.25 | 1.62e-6 | 8.72e-6 | 8.51e-6 |
| 55 | 0.125 | 3.83e-7 | 2.05e-6 | 1.95e-6 |

时域前 4 拍平滑加载，比较第 47、48 拍漂移，再与第 48 拍对照。最细步的三类误差均须低于 1e-4。此表只覆盖线性、分段均匀的时域与频域解。9 段投影按线性半径计算体积，原生输入未指定 E 时实际采用指数半径和 Olufsen 刚度。后者单独与非线性有限体积模型比较。两组都未验证病变定位的可辨识性。
