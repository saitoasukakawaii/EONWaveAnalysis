# 狭窄与动脉瘤的波分析

本页区分两类结果。第一组对照 Jin 与 Alastruey **公开的原始波形**，检验误差、压降和能流分析。第二组用 EON 的线性 1D 求解器和 0D 负载独立研究反射及透射。两者的几何和方程不同。

![原文颈动脉算例、压力损失及独立模拟的反射和透射](../validation/jin2021.svg)

## 复算

运行时只需 C++20 标准库。读取原始工作簿需要 Python 3 和 openpyxl，重绘图需 Matplotlib。验证脚本写入新目录。首个脚本下载四个带版本的附件，核对 SHA-256，并输出 `manifest.json`。验证时从 GitHub Actions 下载的同名文件也可作离线缓存。

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j2
ctest --test-dir build --output-on-failure
python3 -m pip install openpyxl==3.1.5 matplotlib
python3 tools/jin_data.py build/reference
python3 tools/validate_jin.py build/eon-lesion build/reference results/jin
python3 tools/audit_jin.py build/reference
python3 tools/solve_lesion.py build/eon-periodic build/eon-lesion results/jin
python3 tools/plot_jin.py results/jin results/jin/figure.svg
```

[全量误差表](../validation/jin2021.csv) · [时间轴敏感性](../validation/jin-grid.csv) · [散射验证](../validation/jin-scattering.json) · [自动化验证及原始输出](https://github.com/saitoasukakawaii/EONWaveAnalysis/actions/workflows/jin.yml)

## 单个算例

```bash
d=results/jin/cca/Stenosis_75%_Ls48/with
build/eon-lesion "$d/model.csv" results/lesion --reference "$d/reference.csv" \
  --rho 1060 --area 2.8274333882308137e-5 --speed 6.63521023013731 \
  --source Jin2021-Table2-R1-equivalent --bins 20 --floor 0.0001
```

输入是一拍同步、等间距的 SI 数据。每拍 N 点覆盖时长 NΔt，周期端点只保留一次。完整表头为 `t,prox_p,mid_p,dist_p,prox_q,mid_q,dist_q`。对应时间（s）、近端、中部和远端的压力（Pa）及流量（m³/s）。沿下游方向为正。仅有压力时去掉后面三列。可选参考文件必须含相同时间戳和通道。C++ 入口见 [lesion.hpp](../include/eonwave/lesion.hpp)。

| 文件 | 内容与条件 |
|---|---|
| `summary.csv` | 平均压降及可计算的功率差、对照误差 |
| `errors.csv` | 有参考时输出逐通道 RMS、最大绝对和有符号峰谷误差，使用比值，汇总表才乘 100 |
| `flux.csv` | 指定两端共同参考面积 `--area`（m²）并提供流量时，输出逐点近、远端能流与差，单位 W |
| `scattering.csv` | 再给出 `--speed`（m/s）和 `--source` 时输出正频率复压力比，实部与虚部分列 |
| `report.md` | 记录采样率、密度、面积、波速来源、滤波、阈值、时差和模型假设 |

### 误差、压降与能量

根据 [Jin & Alastruey（2021）](https://pmc.ncbi.nlm.nih.gov/articles/PMC8086929/) 式 2.8–2.11，压力逐点相对参考压力，流量相对参考峰值。RMS 取误差平方的均值再开平方。收缩、舒张指标分别比较最大值与最小值，保留符号。压力谷值按参考谷值归一，流量谷值仍按参考峰值归一。

$$
\delta P=\overline P_{prox}-\overline P_{dist},\qquad
\Phi=Q\left(P+\frac{\rho}{2}\left(\frac{Q}{A}\right)^2\right),\qquad
\Delta\bar\Phi=\overline{\Phi_{prox}-\Phi_{dist}}.
$$

压降绝对误差除以参考近端平均压力。平均能流差的绝对误差除以参考近端平均能流，仅正分母有效。能流采用共同固定面积近似截面平均速度。瞬时能流差包含暂时储能。解释为平均耗散前，要核对周期稳态、无侧支、压力基准和净流量平衡。[汇总表](../validation/jin2021.csv) 保留两端平均流量差。面积并非逐点测量，能流结果只作参考，不能直接当作论文的三维耗散值。

### 反射、透射与可辨识性

取实参考阻抗 $Z_0=\rho c/A$，在近端与远端分别以 $F=(\widehat P+Z_0\widehat Q)/2$ 和 $B=(\widehat P-Z_0\widehat Q)/2$ 分波。近端与远端编号分别为 1、2。默认导出 $B_1/F_1$、$F_2/F_1$，包含下游负载返回波。采用矩形窗 DFT，不做时间平移、平滑或相位拟合。`--timing-bound` 给出通道相对时差上界（秒），相位界 $2\pi f\Delta t$ 不等于反演系数的误差界。

仅当测点之间的系统线性、互易、镜像对称且两端参考阻抗相等时，可加 `--symmetric`。本项目增加的两端口分析通过偶、奇模态联立求解

$$
s_+=\frac{B_1+F_2}{F_1+B_2},\quad
s_-=\frac{B_1-F_2}{F_1-B_2},\qquad
R=(s_++s_-)/2,\quad T=(s_+-s_-)/2 .
$$

只要一种模态激励不足，单次测量就无法确定 R 与 T。程序同时检查相对入射幅值阈值、浮点噪声和两模态的条件数，无效值留空。`passivity_gain` 为两模态幅值中的较大者，显著超过 1 应复核模型和信号。不要给普通分叉、非对称狭窄或非线性实测波形直接套用该假设。所得系数包含两测点之间的正常管段传播。

## 公开数据的核对结果

作者为 Weiwei Jin、Jordi Alastruey（2021），[原文 DOI](https://doi.org/10.1098/rsif.2020.0881)。补充材料按 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) 使用。这里进行了单位转换、时间匹配、指标计算和重绘。数据条目标题与实际附件存在错位，以下按文件编号、工作表和校验值映射。见 [下载脚本](../tools/jin_data.py)。

| 实际附件 | 内容 | 纳入的对照组数 |
|---|---|---:|
| [001 · 27397405](https://figshare.com/ndownloader/files/27397405) | 颈总动脉基线和 11 对有、无狭窄损失模型的 1D 波形，对照 3D | 23 |
| [002 · 27397396](https://figshare.com/ndownloader/files/27397396) | 腹主动脉基线与动脉瘤 1D / 3D | 10 |
| [003 · 27397402](https://figshare.com/ndownloader/files/27397402) | 体外实验与 1D 的平均压力波形，无分站流量对照 | 3 |
| [004 · 27397399](https://figshare.com/ndownloader/files/27397399) | 分叉三种几何的母支与两个子支，逐支比较 | 9 |

共 45 组、261 条通道。数值对照采用 1.1 s 周期，3D 每 10 ms 一点，1D 每 1 ms 一点，仅取共有的 110 个时间戳，未额外抗混叠滤波。体外数据为 1 s 周期的 1000 个时刻。8 张额外尺寸表只有 110 个时间戳却有 1100 个数值，且没有相应 3D 对照，未纳入统计。长病变工作表的测点标签与短病变相同，保留原列次序，无法仅凭列名确认所有测点都在病变两端外 5 mm。

- 75% 面积狭窄、长 48 mm 的案例中，论文所附 1D 数据的近端压力 RMS 从 5.216% 降至 1.283%，与图 4 的 5.2%、1.3% 一致。无修正、有修正及 3D 的平均压降依次为 2.723、7.363、8.711 mmHg。
- 在 11 对颈动脉案例中，10 对的近端压力 RMS 和压降误差均下降。25% 面积狭窄、长 48 mm 的案例近端压力 RMS 从 0.437% 升至 0.585%。
- **未完全对齐的数值**。80% 面积狭窄、长 48 mm 的修正案例近端压力和远端流量 RMS 为 5.473%、3.218%，超过正文所述 4.9%、2.6% 上界。独立将 3D 周期线性插值到 1 kHz 后为 5.463%、3.202%，差异仍在。未调整时间或阈值强行匹配。以上均为对作者已发布结果的复算，不能作为 EON 求解误差。

## 独立的 1D–0D 数值实验

[求解脚本](../tools/solve_lesion.py) 读取已对齐的基线近端流量作为驱动。颈动脉与主动脉的参考半径分别假设为 3、12 mm，取自 [Xiao 等的基础模型](https://kclpure.kcl.ac.uk/portal/files/10127272/Xiao_Alastruey_Figueroa_2013_A_systematic_comparison_between_1_D_and_3_D_hemodynamics_in_compliant_arterial_models.pdf) 的尺度。局部参考波速由 Jin 表 2 的 $R_1$ 反推 $c_0=R_1 A_0/\rho$。原始波形的分波也使用同一等效阻抗。密度取 1060 kg/m³，动力黏度取 0.004 Pa·s，速度剖面指数为 2。

`eon-periodic --resistance explicit` 接收表头 `id,rp_pa_s_m3,rd_pa_s_m3,c_m3_pa`，允许周期求解时独立指定两个电阻与顺应性。原有时域特征线仍要求近端电阻与管段匹配。使用论文表 2 的负载及下游零压，另用纯阻抗末端重算，比较两次分离的 R、T。

病变长 48 或 80 mm，半径按正弦平方平滑变化，假设壁厚与弹性模量之积固定，局部波速按半径平方根的倒数缩放。两侧各设 10 mm 直管，取其中点作为测点。面积狭窄定义为 $1-A_{min}/A_0$，瘤体比值为 $A_{max}/A_0$。使用 20 个谐波。没有引入论文式 2.6 的非线性经验损失，未求解 3D 涡流或壁面剪应力。

41 单元下第 10 谐波（9.09 Hz），75% 面积狭窄的 $|R|$、$|T|$ 为 0.305、0.893，四倍截面动脉瘤为 0.816、0.576。最严重两组另用 81 单元复算。全部 11 次几何计算更换末端后，20 个频率的复系数最大绝对差约 $4\times10^{-12}$。这只验证在已知对称线性条件下分离末端返回波的能力。
