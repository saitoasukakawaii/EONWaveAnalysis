# EONWaveAnalysis

用于 0D–1D 心血管模型的离线波分析。C++20 库 `EON::WaveAnalysis` 和命令行 `eon-wave` 共用同一组计算函数，运行时仅依赖 C++ 标准库。采用 SI 单位，流量以从根部流向末端为正。

## 0.21 压力依赖顺应性和波源分解

`eon-wave --elastic-reservoir` 根据平方根管壁关系计算随压力变化的总顺应性。以非线性 1D 管网和 28 个 0D 末端的连续两拍停流压力为参考，基线细网格上的历史压力均方根误差由固定顺应性 W2 的 284.50 Pa 降至 101.16 Pa。粗网格和三出口扰动算例也得到约 64% 的降幅。

`eon-wave-55 --matched` 生成纯电阻匹配分支。后处理同时使用历史和匹配波形时，可在每个测点查看心源、血管反射、本拍外周和既往心搏对压力、流量、脉压及压力功的贡献。该分解仍依赖线性叠加假设。

[说明和命令](docs/storage.md) · [双网格与扰动检验](validation/storage-check.csv) · [各测点贡献](validation/storage-sources.csv) · [第 27 段波形](validation/storage-m27.csv)

![压力依赖顺应性和波源分解](validation/storage21.svg)

## 0.20 非线性末端参数更新与停流波分析

`tools/refine55.py` 用周期 1D 解估计参数灵敏度，每次更新都由非线性 1D 管网和 0D RCR 末端检验。0.19 的误定位算例经过两次更新，预设组合 11、26、47 的相对误差从 15.24% 降到 0.085%，另一组为 2.02%。仅比较线性初排的两个候选，使用无附加噪声的模拟数据。

`eon-wave-55 --history` 从同一状态连续暂停两拍射血。`eon-wave --distributed ... --arrest ...` 对比历史压力与入口方向波强度。相对非线性停流解，分布式 W2 的两拍均方根误差为 281 Pa，单指数为 393 Pa。

[方法与复算](docs/refine.md) · [迭代记录](validation/refine-iterations.csv) · [留出测点](validation/refine-held.csv) · [停流验证](validation/arrest-summary.csv)

![末端参数更新和两拍停流验证](validation/refine20.svg)

## 0.19 多出口反演、波形贡献与非线性复算

`eon-infer --sparse 3` 比较零到三个末端变化的模型。在 55 段动脉、28 个 RCR 末端的算例中，程序检查 3683 个组合，分别计算每处变化对压力和流量的贡献，并在通过判定后导出局部反射谱和参数条件标准误。

周期模型准确找到了预设的 11、26、47 号。对非线性模型生成的两套网格数据，线性反演都误把 31 号排在 26 号前面。两次均检测到模型失配并停止导出替换负载。粗网格上用原生求解器复算前两名后，预设组合的误差较小。另做的 70 次双出口加噪试验中，27 次正确定位，42 次未确定，1 次误定位。

[方法与运行示例](docs/sparse.md) · [候选排名](validation/sparse-selection.csv) · [非线性复算](validation/sparse-replay.csv) · [加噪试验](validation/sparse-sweep.csv)

![三处变化的压力贡献及非线性复算](validation/sparse19.svg)

## 0.18 双出口反演与测点选择

`eon-infer --pair` 联合估计两个 0D 末端的远端电阻和顺应性，按 1D 管网的频率响应计算两者交互。`--design` 按基线模型选点，`--suggest` 比较候选解，推荐能区分它们的补测通道。

在 55 段动脉模型中遍历 378 种出口组合。自动选出的 11 路信号难以区分 11、47 号和 8、47 号组合。补测第 9 段流量后，两套网格都定位到预设的 11、47 号。原始几何配合三路信号曾误定位到 40、47 号。另做的 14 组加噪试验中，最多补测一路后，4 组正确定位，10 组仍未确定。

[文献、用法与判定](docs/pairs.md) · [双网格结果](validation/pair-native.csv) · [独立测点复算](validation/pair-replay.csv) · [逐组试验](validation/pair-sweep.csv)

![双出口反演与补测验证](validation/pairs18.svg)

## 0.17 多测点反演与反射源定位

新增 `eon-infer`。输入两种状态的入口流量和同步测量，搜索单个发生变化的 RCR 末端，估计远端电阻 Rd、顺应性 C 和局部反射谱。支持弹性壁及黏弹性壁。信号不足、多个候选接近或模型不吻合时，程序保留诊断信息，不导出替换负载。

在 55 段原生 0D–1D 算例中，第 47 号出口的 Rd 设为基线的 1.6 倍，C 设为 0.7 倍。单靠入口压力无法区别 47 与 53 号出口。加入第 42 和 43 段流量后，两套网格都定位到 47 号。细网格反演倍率为 1.5796 和 0.6661。逐出口独立试验中，入口压力加十路流量在无噪声时唯一定位 18/28 个出口，加噪时为 11/28。

[模型、用法和限制](docs/inverse.md) · [原生双网格结果](validation/inverse-native.csv) · [未参与拟合的测点](validation/inverse-replay.csv) · [28 个出口逐例结果](validation/inverse-sweep.csv)

![反射位置辨识、测点布局与非线性复算](validation/inverse17.svg)

## 0.16 黏弹性血管壁与跨心拍波形

`eon-track --loads` 在树状 1D 管网中计算 Kelvin–Voigt 黏弹性壁、流体黏性和 0D 末端共同作用下的瞬态波形。可指定逐段材料，按最后一次外周反射的出口分组，或用 `--beats` 从静息启动，分离当前心拍和先前心拍的贡献。

用 [Alastruey 等（2011）](https://pmc.ncbi.nlm.nih.gov/articles/PMC3278302/) 表 2 的硅胶管参数和合成流量，在左肾动脉中点，黏弹性壁的 5–20 Hz 带内流量幅值为弹性壁的 29.8%。另在 55 段、28 个 RCR 末端的算例中，第 18 拍胸主动脉中点的压力和流量与周期稳态解相差 0.0018% 和 0.0053%（相对 L²）。

[模型、适用范围与复算](docs/dispersive.md) · [37 段幅相对照](validation/cq37.csv) · [55 段逐拍收敛](validation/cq55.csv) · [第 18 拍波形](validation/cq55-history.csv)

![流量频率响应、跨心拍压力贡献和逐拍收敛](validation/dispersion.svg)

## 0.15 时域追踪中的 0D RCR 外周反射

`eon-track --rcr` 现可直接输入流量或前向压力。用 1D 特征线传播和 0D 三元件 Windkessel 末端计算导管波、仅一次及多次外周反射。加 `--reflections` 可按最后一次外周反射的出口分解波形。

在 55 段动脉、28 个 RCR 末端的小脉冲算例中，相对原生 1D 细网格解，入口后向压力的外周分量误差由仅一次外周反射时的 11.88% 降至 **0.112%**。第 27 段中点流量外周分量的误差由 34.36% 降至 **0.185%**。

[方法与复算](docs/rcr-tracking.md) · [双网格对照](validation/rcr-check.csv) · [28 个末端](validation/rcr-terminals.csv) · [入口波形](validation/rcr-root.csv) · [第 27 段波形](validation/rcr-probe.csv)

![0D 末端对入口压力和胸主动脉流量的影响](validation/rcr55.svg)

## 0.14 反射位置、多次反射与末端负载验证

`eon-track --reflections` 按反射次数、最后一次折返的节点和入射血管分解波形。树状网络另给出从测点到各下游节点的距离、往返时间及压力增益。方法沿用 [Alastruey 等（2009）](https://doi.org/10.1007/s10665-009-9275-1) 的时域传播与散射模型。

在 55 段动脉模型中，将第 26 段的 0D 末端电阻从 Zc 提高到 3 Zc。相对独立的 1D 有限体积细网格解，只保留首个回波时，入口后向压力变化的相对 L² 误差为 60.86%。计入多次反射后为 **1.22%**。位置归因依赖已知网络和边界条件。

[方法、复算与局限](docs/reflections.md) · [55 个反射位置](validation/returns55.csv) · [双网格误差](validation/returns-check.csv) · [逐点波形](validation/returns-paired.csv)

![从主动脉根部看各分支的回波增益与改变第 26 段负载后的后向压差](validation/returns55.svg)

## 0.13 非线性波分离与原生 55 段联算

`eon-wave --nonlinear` 根据瞬时截面积计算局部波速和特征线速度，分离压力、速度、流量及波强。增加 `--events .01` 可比较恒波速与变波速下的 FCW、FEW、BCW、BEW。依据 [Willemet 与 Alastruey（2015），式 2、4–9](https://pmc.ncbi.nlm.nih.gov/articles/PMC4286649/)。

可选原生程序 `eon-wave-55` 以 EONCardio1D 非线性有限体积管网连接 28 个 0D RCR 末端。两套网格各计算 14 拍。第 27 段中点的细网格波速为 4.986–5.341 m/s。第 10 段前向波强的网格间相对 L² 差为 15.66%，解释局部峰值时需考虑离散误差。

[计算方法与复算](docs/nonlinear.md) · [56 个测点](validation/nonlinear55.csv) · [三段原生分叉](validation/nonlinear-bifurcation.csv)

![非线性压力分离、局部波速、方向波强与整拍波强比](validation/nonlinear55.svg)

## 0.12 局部波速和早期反射

按 [Alastruey（2011），式 4–9](https://pmc.ncbi.nlm.nih.gov/articles/PMC3111821/) 比较 PU、平方和、lnDU、QA 和 D²P 五种局部波速估计。`eon-wave --beat` 新增 `local_speed.csv`，记录拟合窗口、R²、PU 与 lnDU 的均值和早期后向／前向波强比。原有分波继续使用给定波速。

`eon-periodic --area` 可从 1D 管壁和 0D 末端联算结果输出瞬时截面积。在 55 段弹性树的第 10 段中点，将 RCR 末端换成特征电阻后，早期波强比从 29.64% 降至 1.65%，PU 估计从 46.70 降至 18.50 m/s。模型参考值为 14.30 m/s。两次拟合的 R² 都超过 0.997。

[方法与复算](docs/local-speed.md) · [55 段误差及覆盖率](validation/speed55.csv) · [第 10、27 段对照](validation/speed-sites.csv) · [原生非线性分叉](validation/native-speed.csv)

![局部波速、早期波强比、共同测点误差和原生分叉对照](validation/speed.svg)

## 0.11 狭窄与心脏、动脉波的双向耦合

`eon-heart --stenoses` 将有符号非线性压降接入 0D 心脏和 1D 分叉节点。可同时分析多处狭窄、反流、局部耗散及上下游波形。`eon-lesion --stenosis` 用给定近端流量估算压降。采用 Jin 与 Alastruey（2021）的经验系数，集总近似在 11 组公开颈动脉算例中均低估平均压降。

[模型、命令与误差](docs/stenosis.md) · [参数样例](examples/jin2021/stenoses.csv) · [11 组公开对照](validation/stenosis-drive.csv) · [55 段闭环与步长检查](validation/stenosis-loop.csv)

![颈动脉压降对照、局部反射系数与母支后向波强](validation/stenosis.svg)

## 0.10 狭窄与动脉瘤分析

新增 `eon-lesion`，对照近、中、远端波形，计算跨段压降、能流差和频域反射与透射。复算 Jin 与 Alastruey（2021）的 45 组公开波形对照。另用 1D 对称管段和 0D RCR 研究下游返回波的影响。`eon-periodic --resistance explicit` 支持直接指定 Rp、Rd、C。

[复算说明与未对齐项](docs/lesion.md) · [45 组原始指标](validation/jin2021.csv) · [两端口散射验证](validation/jin-scattering.json) · [原始数据和工作流](https://github.com/saitoasukakawaii/EONWaveAnalysis/actions/workflows/jin.yml)

![颈动脉狭窄波形和压降对照、对称管段的反射与透射](validation/jin2021.svg)

## 0.9 心脏与 55 段动脉的闭环波分析

新增 `eon-heart`。单心房、单心室、双动态瓣膜与 1D 动脉树、28 个 RCR 出口和静脉回流双向耦合。可比较外周阻力和心室收缩力变化对压力容积环、射血、波强与心室功的影响。

[模型依据、复算与适用范围](docs/heart.md) · [参数文件](examples/aramburu2024/heart.csv) · [验证结果](validation/heart55.json)

![压力容积环、入口流量、瓣膜开度与波强](validation/heart55.svg)

## 0.8 主动脉瓣口反射与黏弹性管壁

`eon-wave --valve` 按指定压力基准计算主动脉入口的有效反射系数。`eon-periodic` 支持逐段 Kelvin–Voigt 壁参数和纯阻性末端，输出复特征阻抗、前后向压力波、衰减与色散。

[公式、使用方法及验证边界](docs/valve-wall.md) · [37 段硅胶管参数](examples/alastruey2011/table2.csv) · [频率响应与细分误差](validation/silicone37.json)

![55 段动脉的瓣口反射与 37 段硅胶管的频率响应](validation/valve-wall.svg)

## 0.7 整周期传播、启动与停流

新增 `eon-periodic`，支持线性 1D 血管、0D RCR 末端和可选黏性阻力。频域求解周期压力、流量及输入阻抗。无黏性时可从静息状态逐拍推进，并从同一状态分出继续射血和暂停两拍两种情形，将末端流量传给已有储库压力分析。

[55 段动脉复算与使用说明](docs/periodic.md) · [参数及数值对照](validation/periodic55.json) · [原始结果](https://github.com/saitoasukakawaii/EONWaveAnalysis/actions/workflows/periodic.yml)

![胸主动脉压力和流量分离、启动、停流](validation/periodic55.svg)

## 0.6 多路径波追踪与 55 段动脉模型

新增 `eon-track` 和 C++ API，支持树状与环路网络、重复反射、指定节点途经分析和前向压力驱动的波形重建。已用 Alastruey 等（2009）的两个小网络及 55 段动脉模型开展验证。

[输入格式、复算命令、论文差异与原生 1D 误差](docs/tracking.md) · [三套网络参数](examples/alastruey2009)

![胸主动脉中点脉冲响应与右颈总动脉路径贡献](validation/tracking.svg)

## 0.5 基于 Alastruey 等工作的联合波分析

- 用 `--history` 或 `--distributed` 分解既往心搏和本周期压力，比较原始与修正波强。后者使用正常射血和停止射血时的末端流量。
- 用 `--w3` 计算波足对齐后的储库压力及超额压力。用 `--matched` 读入匹配末端的 1D 复算，分离外周、导管、心源和血管源分量。
- [计算公式、数据规范及原生联算示例](docs/alastruey.md) · [EONCardio0D 和 EONCardio1D 验证任务](https://github.com/saitoasukakawaii/EONWaveAnalysis/actions/workflows/replay.yml)

## 0.4 频率相关负载与多次反射

`--network` 计算有根树各站点的复阻抗、反射和压力增益。`--rcr ID Rp Rd C` 为指定末端配置三元 Windkessel 负载。新增 `network.csv` 和 `reflections.csv` 分别记录站点灵敏度、频域观测误差及根部首回波与高阶反射。详见[网络模型与验证](docs/network.md)。

## 0.3 全库压力分析与波事件

- `eon-pwdb` 直接从 PWDB 压力文件批量计算，不需要流量和拓扑。
- `eon-wave --beat` 支持附加 `--shoulder-ms 32` 识别肩峰候选，以及 `--events 0.01` 识别 FCW、FEW、BCW、BEW，记录峰值与积分。两个选项默认关闭。
- [运行命令、定义及限制](docs/cohort.md) · [全量 PWDB 验证结果](validation/pwdb-v03.md)

## 单周期分析

在命令末尾增加 `--beat`，即可在原有输出之外生成以下文件。输入应为一个完整周期，首尾不重复。多周期数据请用 `--cycle N` 选取一个周期。

| 文件 | 分析内容 |
|---|---|
| `pulse.svg` | 逐测点压力波形、切线波足、峰值、切迹候选、P1/P2 和压力–速度环 |
| `pulse.csv` | SBP、DBP、平均压、脉压、最大升压速率、波足、收缩峰、切迹候选、可分辨的 P1/P2、AP、AIx，以及 PU 环和平方和法局部波速 |
| `velocity_waves.csv` | 独立的压力–速度分离和增量波强。优先使用瞬时面积计算速度，缺少面积时使用参考面积 |
| `local_speed.csv` | 五种局部波速、PU 与 lnDU 的均值、拟合窗口、R² 和早期波强比。面积相关列需要瞬时面积 |
| `transit.csv` | 波足和互相关两种时延、路径波速、脉压放大比。支持用 `--pair UP DOWN METRES` 指定跨分支有效距离 |

![合成双峰波形与压力–速度环](examples/pulse.svg)

另提供 [PWDB 转换工具](tools/pwdb.py)。数据准备、计算公式、时序对齐、质量标记及外部基准见 [单周期分析指南](docs/pulse.md)。这些测量不会自动改写拓扑中指定的波速。

## 运行四测点分叉示例

需要 CMake 3.16+、支持浮点 `from_chars` 的 C++20 工具链。生成示例和运行端到端测试需要 Python 3。以下为 Linux 单配置构建命令。

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel
ctest --test-dir build --output-on-failure
python3 examples/generate.py > build/signals.csv
./build/eon-wave examples/tree.csv build/signals.csv results \
    --cycle 1 --bins 32 --timing-bound 0.0005 --rc 1e8 1.5e-8 1000 9500
```

打开 `results/report.md` 查看测点、波速来源、滤波与相位约定及前后向波时空图。输出目录必须是新路径。示例参数仅为合成测试所用。

| 结果文件 | 包含内容 |
|---|---|
| `waves.csv` | 压力与流量分离、增量、净波强和方向波强、增量波功率、水力功率、根部储库压和超额压 |
| `stations.csv` | 波速与来源、特征阻抗、反射幅度比、反向与正向增量波功率累计比、理论反射与透射、各子支分得的入射功率比例 |
| `spectrum.csv` | 压力流量复谱、频域输入阻抗和反射系数的实部、虚部、幅值、相位与相对时序误差界 |
| `propagation.csv` | 最近已测上游至本点的复透射率、原始和分叉修正衰减、相位时延、相速度频散、相位残差 |
| `spacetime.svg` | 多位置前后向压力变化，共用色标。各行按拓扑表顺序排列，标记距根部的路径长度，分支间不插值 |
| `sources.csv` | 单次反射候选、理论往返时间、预测及拟合增益、带符号匹配度、时延重叠及超窗标记 |

空字段表示未启用、未提供、分母过弱或无法解析。分离压力以首样本为基准。色图最多显示 960 列，各列使用对应时间段平均值，数值表保留原采样率。

## 接入求解器

[拓扑表](examples/tree.csv) 使用以下固定表头，父节点在前。根节点代表观测入口，父字段空、长度为零，面积和波速对应入射管。其余节点位于所属入边的末端，长度是到父节点的路径长度，面积和波速代表该段。可插入无测量的分叉节点来表达真实分支位置。

```csv
id,parent,length_m,area_m2,c_m_s,c_source,load_pa_s_m3
aorta,,0,0.0004,5,model,
distal,aorta,0.2,0.0004,5,model,26500000
```

仅叶节点可填末端实电阻（Pa·s/m³）。留空表示未知。只做局部分析可仅提供根节点。标识符使用英文字母、数字、下划线和连字符。输入为无引号、逗号分隔的 UTF-8 纯文本，数值不带单位，来源字段不得含逗号。

信号表以 `t`（秒）及每个测点的 `<id>_mid_p`（Pa）、`<id>_mid_q`（m³/s）为列。根部必须提供，其他节点可成对省略。兼容 EONCardio1D 的 [boileau-loaded-network 采样列](https://github.com/saitoasukakawaii/EONCardio1D/blob/main/tests/boileau_loaded_network.cpp)。默认忽略额外列。启用单周期分析后读取可选的 `<id>_mid_area`（m²）。使用管段中点数据时，按实际中点距离设置拓扑，避免把中点当成分叉口。所有测点共享时间轴，至少三行，步长相对偏差不得超过 1e-6。外部重采样应事先记录滤波及相位影响。

| 选项 | 作用 |
|---|---|
| `--cycle N` | 从有 `cycle` 列的文件选取一个周期。默认使用全部行 |
| `--rho RHO` | 密度，默认 1060 kg/m³ |
| `--bins K` | 最多计算 K 个正频率，默认 32，另含直流，低于奈奎斯特频率 |
| `--floor REL` | 谱分母相对阈值，默认 1e-8 |
| `--smooth` | 同时对 P、Q 作周期对称三点滤波。仅适用于周期首尾可拼接的数据，默认关闭 |
| `--timing-bound S` | 以秒给出任意一对通道的相对时序误差上界，未知时省略 |
| `--rc R C Pinf P0` | 启用根部流量驱动的二元储库，依次为阻力、顺应性、渐近压及初始储库压，单位为 Pa·s/m³、m³/Pa、Pa、Pa |

## 链接 C++ 库

通过 `add_subdirectory` 引入项目，或执行 `cmake --install build --prefix /path/to/prefix`，将前缀加入下游项目的 `CMAKE_PREFIX_PATH` 再调用下列命令。

```cmake
find_package(EONWaveAnalysis CONFIG REQUIRED)
target_link_libraries(my_solver PRIVATE EON::WaveAnalysis)
```

```cpp
#include <eonwave/wave.hpp>
using namespace eon::wave;
Analysis postprocess(const Series& t, const Series& p, const Series& q) {
    Vessel vessel{0.0004, 5.0, "model"};
    return analyze(t, p, q, vessel);
}
```

详细接口见 [wave.hpp](include/eonwave/wave.hpp)，公式、相位约定、验收值和限制见 [分析方法](docs/methods.md)。常规测试使用解析信号、合成树和仿照 PWDB 格式生成的样本。公开虚拟受试者压力回归由独立工作流执行。未进行患者数据、临床或完整求解器联合验证。
