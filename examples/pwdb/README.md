# PWDB 小样本

来源为 Charlton 等的 [Pulse Wave Database v0.2.0](https://zenodo.org/records/3275625)，按 [ODC PDDL 1.0](https://opendatacommons.org/licenses/pddl/1-0/) 公开。方法见 [Charlton 等（2019）](https://doi.org/10.1152/ajpheart.00218.2019)。数据为数值模拟。

## 同步压力、速度和截面积

[PUA.csv](PUA.csv) 取 `pwdb_data.mat` 中 13 个测点各自的第 1 和第 4,374 个个体。`site,subject` 是原测点和原编号。时间为秒，参考面积为 m²，密度为 kg/m³，参考波速为 m/s。每个半开周期后续列为 500 Hz 的 P、U、A 三元组，单位依次是 mmHg、m/s 和 m²。末尾只补 NaN。见[单位核验、位置、输出及全库比较](../../docs/pwdb-speed.md)和[拟合公式](../../docs/wall-fit.md)。

```sh
build/eon-pwdb --pua --bins 20 --timing-bound .001 < examples/pwdb/PUA.csv > build/local.csv
build/eon-pwdb --paths examples/pwdb/paths.csv --timing-bound .001 < build/local.csv > build/paths.csv
python3 tools/pwdb_pua.py /path/to/pwdb/pwdb_data.mat AorticRoot ThorAorta AbdAorta IliacBif Carotid SupTemporal SupMidCerebral Brachial Radial Digital CommonIliac Femoral AntTibial --subjects 1 4374 > build/PUA.csv
cmp examples/pwdb/PUA.csv build/PUA.csv
python3 tools/pwdb_paths.py /path/to/pwdb/pwdb_data.mat --subjects 1 4374 > build/example-paths.csv
cmp examples/pwdb/paths.csv build/example-paths.csv
```

[paths.csv](paths.csv) 给出同一批个体各 11 条路径的有效距离和根部周期。每个测点的起点与波足由 `--pua` 的输出提供。另附 [path-clock-cases.csv](path-clock-cases.csv)，为第 50、82、4357 号的七站时钟和测得波足，含模拟 PPG 起点与设定心率，用于[起点敏感性检验](../../docs/pwdb-paths.md)。后者由 `tools/validate_pwdb_paths.py` 从 `measurements.csv` 与 MAT 输入生成。

## 波足时差

[transit-pressures.csv](transit-pressures.csv) 按测点和原编号保留 7 处各 8 条双精度记录。`onset_s` 以主动脉根为零，`samples` 为点数，后续为 500 Hz 的压力（mmHg），空列只在末尾。[transit-reference.csv](transit-reference.csv) 单列 88 组路径的长度和两种公开速度。编号 1、6、20、117、520、914、1246、2261 用来覆盖不等拍长、最低点、半拍边界、等斜率与基线交换。详见[逐对复算](../../docs/pwdb-transit.md)。

[transit-clocks.csv](transit-clocks.csv) 另列原始压力和模拟 PPG 起点。增加第 212、498 和 1123 号，用来检验恢复跨拍信息时全路径配对和 PPG 各自的作用。起始时刻按二进制双精度原样读入，保留全部小数位。

```sh
python3 tests/pwdb_transit.py --scipy
python3 tools/validate_pwdb_transit.py /path/to/pwdb build/transit --check
cmp examples/pwdb/transit-clocks.csv build/transit/transit-clocks.csv
cmp examples/pwdb/transit-pressures.csv build/transit/transit-pressures.csv
cmp examples/pwdb/transit-reference.csv build/transit/transit-reference.csv
```

## 恢复归档压力

用 `build/eon-pwdb --a3-replay < examples/pwdb/PWs_precise_P.csv` 同时读取[归档和整数判定](../../docs/pwdb-replay.md)。十进制量化后的 `PWs_fixture_P.csv` 无法还原原始 Pa。[replay-boundaries.csv](replay-boundaries.csv) 的五行依次是股动脉 561 号、股动脉 93 号、胫前动脉 2009 号、股动脉 596 号和胫前动脉 3391 号。分别覆盖舒张期峰缺失、仅在整数判定下缺少舒张期峰、仅在整数判定下缺 b 点、去掉重复端点后舒张期峰改变、两个等高最低点导致的回退差异。由 `validate_pwdb_replay.py` 写出，可和这里的文件逐字节比较。

## 压力标志点

[PWs_fixture_P.csv](PWs_fixture_P.csv) 每行一个半开周期，500 Hz、mmHg。`Subject Number` 在本文件中是新行号。用 [cases.csv](cases.csv) 的 `id` 找到测点、原始 `subject`、年龄、有效点数和参考字段。`_T` 为秒，`_V`、AP、PP 为 mmHg，AI 为百分数。脚本保留原压力的十进制读数，重排表头、空格及尾部 NaN。参考时刻和 AP 均维持原始导出值。

[PWs_precise_P.csv](PWs_precise_P.csv) 按相同行号存放从 `PWs_mat.zip` 读取的双精度样本。13 个测点各取每个年龄组的最小编号，共 78 行。另选 12 条记录覆盖参考时钟差异、标志点缺失、导数回退、次序冲突及已知大误差。第 32 行是颈动脉 455。最后六行依次是桡动脉 10、指动脉 11、腹主动脉 2389、肱动脉 913、颞浅动脉 118 和胫前动脉 22。该样本用于程序回归。人群结果用[全库复算](../../docs/pwdb-landmarks.md)。

从项目根目录试用。重建样例需 NumPy，输入目录包含 Zenodo 的 `PWs_csv.zip` 和 `pwdb_pw_indices.csv`。`--mat` 另需 SciPy 和 `PWs_mat.zip`。

```sh
./build/eon-pwdb --a3 < examples/pwdb/PWs_fixture_P.csv > build/landmarks.csv
./build/eon-pwdb --a3-archive < examples/pwdb/PWs_precise_P.csv > build/precise.csv
python3 tools/pwdb_fixture.py /path/to/pwdb build/fixture --mat
cmp examples/pwdb/PWs_fixture_P.csv build/fixture/PWs_fixture_P.csv
cmp examples/pwdb/cases.csv build/fixture/cases.csv
cmp examples/pwdb/PWs_precise_P.csv build/fixture/PWs_precise_P.csv
```
