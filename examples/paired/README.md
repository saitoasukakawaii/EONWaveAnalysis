# 双腔整拍数据

两张表都是本项目生成的**合成观测**。使用独立的非线性时域有限体积求解器 EONCardio1D。参考工况、候选、初始测点和预算见 [paired_case.py](../../tools/paired_case.py) 与 [reference_paired.py](../../tools/reference_paired.py)。本目录不含患者记录或 Stanford 实验原件。

- [observations.csv](observations.csv) 有七种工况、四个原生网格，共 7,168 行。`refinement` 为 2、4 的观测使用节点开口，3、5 使用单元源项。每腔单元数为 20 乘以该值。
- [challenge.csv](challenge.csv) 在确定补充测点后另行生成，12 种新工况，每腔 80 个单元，共 3,072 行。[生成参数](../../validation/paired-challenge-truth.csv)单独存放，拟合脚本不读取。
- 每个 `case,refinement` 组合包含第 14 拍的 256 个等间隔半开样本。`phase_s` 是本拍秒数。压力为相对 8,000 Pa 基准的 Pa，流量为 m³/s，沿入口至出口方向取正。T 和 F 代表真腔、假腔。无平移、归一幅值、相位拟合或附加噪声。

| 列 | 距入口 | 用途 |
|---|---:|---|
| `p_T0` | 6 mm | 真腔压力 |
| `q_F7` | 90 mm | 假腔流量 |
| `q_F13` | 162 mm | 假腔流量 |
| `q_F17` | 210 mm | 假腔流量 |
| `p_F9` | 114 mm | 留出假腔压力 |
| `q_T19` | 234 mm | 留出真腔流量 |
| `q_T@15` | 180 mm | 模型选出的补充测点，位于第 15 个基准单元界面 |

`q_T@15` 和同号的单元中心有半个基准单元的距离差。跟踪物理坐标，落在单元界面的压力或流量取邻近两单元对称平均，随后按原生已接受时刻做三次样条插值。测点均避开实际开口。常规验证只需要 C++20 和 Python 标准库，见[运行步骤](../../docs/paired.md)。

## 可选的原生数据再生成

需要带 `dissection` 支持的 `HREATS-TFBLAB`。节点计算还要求支持 `taps` 和 `nodeTears`。原生来源为 EONCardio1D 的本地开发版，基础提交 `fcc798a`。单元和节点批次使用不同的二进制，摘要见[单元](../../validation/paired-cells.sha256)、[节点](../../validation/paired-nodes.sha256)、[额外工况](../../validation/paired-challenge.sha256)。节点版对 `site16`、60 单元的单元源项复算与原单元版 `fields.csv` 逐字节相同。摘要记录本次使用的文件，不保证不同编译环境下二进制相同。

以下命令在 EONWaveAnalysis 根目录执行，环境中需有 NumPy、SciPy、PyYAML、数 GB 临时空间。`CELL_SOLVER` 和 `NODE_SOLVER` 分别指向相应二进制。每次使用不存在的子目录。

```sh
r=results/native-pairs
python3 tools/reference_paired.py "$CELL_SOLVER" "$r/cells"
python3 tools/reference_openings.py "$NODE_SOLVER" "$r/nodes"
python3 tools/sample_paired.py "$r/nodes" "$r/a" --refinements 2 4 --extra q_T@15
python3 tools/sample_paired.py "$r/cells" "$r/b" --refinements 3 5 --extra q_T@15
cat "$r/a/observations.csv" > "$r/observations.csv"
tail -n +2 "$r/b/observations.csv" >> "$r/observations.csv"
cat "$r/a/native-volumes.csv" > "$r/native-volumes.csv"
tail -n +2 "$r/b/native-volumes.csv" >> "$r/native-volumes.csv"
python3 tools/reference_challenge.py "$NODE_SOLVER" "$r/challenge"
python3 tools/audit_openings.py "$r/cells" "$r/nodes" "$r/first" "$r/coupling.csv" --solver "$NODE_SOLVER"
python3 tools/reference_pair_modes.py "$r/modes.csv"
```

[原生体积核验](../../validation/paired-native.csv)和[新增工况核验](../../validation/paired-challenge-native.csv)按最后两次完整拍边界间的累计量相减。`fl_change_m3` 为假腔面积沿长度积分的变化量。`fl_residual_m3` 再扣除两个开口的有符号净流入。`max_system_defect_m3` 是整份求解器收支表的最大体积缺口。`max_drift_budgets` 是所有通道最后两拍间 RMS 差对预算的最大比。
