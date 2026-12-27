# 用局部波足计算路径波速

`eon-pwdb --paths` 读取两个测点各自裁剪的一拍，保留有符号时差，并在相对计时误差已知时给出波速范围。适合比较 **同一模拟个体、不同周期起点** 的结果。若两处压力本来就逐点同步，`eon-wave --beat` 的[同步波足和互相关](pulse.md)可直接使用。

[脉搏波速度验证建议的术语表](https://doi.org/10.1161/HYPERTENSIONAHA.123.21618)将波速表示为有效距离与传播时间之比。对分叉树上的不同支路，采用[虚拟人群的传播距离定义](https://doi.org/10.1152/ajpheart.00175.2015)，以根部到第二站的路径长度减去根部到第一站的长度。该差可能很小。例如 [PWDB v0.2.0](https://zenodo.org/records/3275625) 中的桡至股仅为 0.0775 m。它表示传播路径的长度差，两站之间无需存在一段直接相连的管道。

![各条路径的波速对局部起点的敏感性](../validation/pwdb-path-clocks.svg)

## 离线试算

从项目目录执行以下命令。只需 C++ 程序和随附的[两个个体](../examples/pwdb/README.md)。

```sh
build/eon-pwdb --pua --bins 20 < examples/pwdb/PUA.csv > build/local.csv
build/eon-pwdb --paths examples/pwdb/paths.csv --timing-bound .001 < build/local.csv > build/paths.csv
```

第 1 号颈至股的有效距离为 0.738 m，波足时差为 0.114155723 s，波速为 6.46485 m/s。若允许相对时差在 ±0.001 s 内变化，波速范围为 6.40871–6.52199 m/s。这个计算仅改变两站的相对时差，距离、局部标志点和周期分支保持不变。区间没有统计置信度含义。

- 标准输入可直接使用 `--pua` 输出，也可只提供 `site,subject,n,onset_s,foot_s`，列顺序任意。`n` 为 500 Hz 下的样本数，至少 16。`onset_s` 为起点相对公共时钟的有符号秒数，绝对值不超过一拍。`foot_s` 从该点起算，属于 `[0,n/500)`。空值或 NaN 表示波足缺失。
- [路径文件](../examples/pwdb/paths.csv)的列顺序为 `path,subject,upstream,downstream,distance_m,reference_period_s`。每行给出同一个体的两个不同测点、正的有效距离和公共参考周期，两者均须自行提供。个体号为正整数，站名用英文字母，路径名以字母开头，后面可用字母、数字、下划线和短横线。两表均为无引号 CSV。`site,subject` 与 `path,subject` 分别须唯一。输出按路径表排序。
- 未列入路径的测点可以保留。指定站点缺行、路径重复、数值非法或读写失败会使进程以非零状态结束，丢弃当次部分输出。已提供记录却检测不到波足时，该路径仅标记 `missing`，后续路径继续。
- `--pua --timing-bound` 控制同一测点的压力和面积时差。`--paths --timing-bound` 控制两个测点的相对传播时差。模型对这两种误差的响应不同。

## 如何判断一次时差是否可用

令 $r(t,T)$ 将时间减去最近的整数个周期，$o_i$ 为局部起点，$f_i$ 为局部波足，$T_i$ 为局部拍长。假设每个波足靠近自己的裁剪起点，真实传播时间短于公共周期 $T$ 的一半。先在局部展开，再取公共周期上的最短有符号差。

$$
s_i=o_i+r(f_i,T_i),\qquad \Delta t=r(s_v-s_u,T).
$$

[C++ 接口](../include/eonwave/pulse.hpp)的 `FootClock` 还允许两端的采样间隔不同。`foot_transit` 取较粗的间隔 $h$。当 $\Delta t\ge h$、$\Delta t>b$ 且 $\Delta t<T/2$ 时，报告 $c=L/\Delta t$。在采样下限允许 $10^{-10}$ 的相对舍入余量。对计时界和半周期，留出 $32\epsilon T$ 的舍入余量。$b$ 为相对计时上界，缺省按 0 判断中心时差。显式给定 $b$ 后，还检查两个端点能否分别产生速度。若均可用，则报告

$$
c_{\min} = L/(\Delta t+b),\qquad c_{\max} = L/(\Delta t-b).
$$

| `status` | `delay_s` | `speed_m_s` |
|---|---|---|
| `resolved` | 有符号时差 | 有效波速 |
| `nonpositive`、`subsample`、`timing_bound` | 保留零、反向或无法分辨的时差 | 空 |
| `local_half_period` | 某一局部波足在半拍边界，且其周期和公共周期不同，无法选定分支 | 空 |
| `half_period`、`missing` | 传播方向有歧义或缺少波足，留空 | 空 |

`range_status` 为 `not_requested` 时未指定误差上界，为 `unresolved` 时中心速度无效。端点遇到 `subsample` 或 `half_period` 等限制时保留中心结果，`min_speed_m_s,max_speed_m_s` 同时留空。`resolved` 时同时给出两端。对给定的局部波足，本接口无法从两条记录单独推断时钟误差、错拍或反射导致的检测偏差。

## 周期起点是否唯一

[PWDB 的导出程序](https://github.com/peterhcharlton/pwdb/blob/5a0d472706b5f87fa1962fa5d1b8412f4e432315/pwdb_v0.1/export_pwdb.m#L257-L270)对负的相对起点加上当地一拍。假如两处周期都等于公共周期，这一步在最终取余时抵消。局部拍长相差一两个点时，换用原始起点等于改动一部分记录的时差。

用[压力和模拟 PPG 导出时刻与全路径约束](pwdb-transit.md)枚举七站的起始样本组合。4,254 人只有一个组合，120 人各有两个。按主动脉根部周期计算时，其中 84 人的两个组合给出相同的传播时间，36 人各有 4 条终点在胫前动脉的路径受影响。[归档检测程序](pwdb-transit.md)只需确认下游旋转量。此处还需知道两个站点相对外部参考周期的时刻，二者对起点的要求不同。

[全库试验](../validation/pwdb-path-groups.csv)对每项采用相同的 48,114 对波足与长度。`export` 为上述命令行采用导出起点时的结果。其余三种均使用恢复的有符号起点，保留每个人全部可行的组合。

| 方法 | 局部偏移 | 公共周期 | 有两种时差 | 至少一组起点使时差改变 | 波速变化可超过 10% | 相对理论速度 MAE，m/s |
|---|---|---|---:|---:|---:|---:|
| `export` | $r(f_i,T_i)$ | 根部拍长 | 0 | 基准 | 基准 | 1.14300 |
| `signed` | $r(f_i,T_i)$ | 根部拍长 | 144 | 3,882 | 260 | 1.13746–1.13854 |
| `sample` | $f_i$ | 根部拍长 | 144 | 4,180 | 330 | 1.14064–1.14172 |
| `configured` | $f_i$ | $60/\mathrm{hr}_{\rm config}$ | 480 | 9,790 | 295 | 1.15700–1.15805 |

理论值取自同一次模拟的 `PWVt_*`。计算整体 MAE 的上下限时，先在每套时钟下平均一个人的 11 条路径绝对误差，再取该人不同可行组合的最小值与最大值，最后对 4,374 人等权平均。上下限用于描述可行范围，程序不按理论速度选择时钟。`configured` 检验用设定心率替代实存拍长的影响。该批数据中 `60/haemods.HR` 等于根部记录拍长，而 `60/config.hr` 和根部拍长未必相等。不能据此断定哪种时钟对外部测量更准确。

[分路径结果](../validation/pwdb-path-clocks.csv)中，`signed` 下有 3,738 组在所有可行起点下都会改变，另 144 组取决于起点。总计 260 组波速变化可超过 10%，其中 234 组在桡至股，15 组在肱至桡，11 组在颈至肱。对三个[边界样例](../examples/pwdb/path-clock-cases.csv)可检查不同原因。

- 第 50 号颈至踝有两个可行的下游起点，原始样本号为 59 或 −330。两者导出的时间完全相同。该站 389 点，根部 388 点，有符号时差分别为 116.725 和 114.725 ms。
- 第 82 号胫前动脉有 359 点，根部 357 点，四条以此站为终点的路径时差均缩短 4 ms。
- 第 4357 号桡至股的原始起点为 −381 和 −376 点。加上各自拍长 404 和 403 点后为 23、27 点。时差由 8.456 ms 变为 6.456 ms。以导出值为基准，改回有符号起点使波速降低 23.65%。

## 全库复算

按[局部波速验证](pwdb-speed.md)准备 `pwdb_data.mat`、`pwdb_pw_indices.csv` 和 `build/pwdb-wall/measurements.csv`。两个转换脚本只需 MAT 文件。用 `--paths cf` 可单独输出颈至股路径。Python 使用 NumPy、SciPy，制图另需 Matplotlib 和中文字体。

```sh
python3 tools/pwdb_paths.py "$DATA/pwdb_data.mat" --subjects 1 4374 > build/example-paths.csv
cmp build/example-paths.csv examples/pwdb/paths.csv
python3 tools/validate_pwdb_paths.py build/eon-pwdb "$DATA" build/pwdb-wall/measurements.csv build/path-clocks --check
python3 tools/plot_pwdb_path_clocks.py validation build/path-clocks.svg
```

[复核脚本](../tools/validate_pwdb_paths.py)会在新目录生成路径清单和 `export.csv`，另对 `local-0.csv`、`local-1.csv` 的两组有符号起点分别调用 C++。只有一个可行组合时，两份输入相同。独立按数组计算的时差和速度区间逐项核对三次命令输出。`clock-choices.csv` 留存每个个体的四种时差与起始样本。

[路径表生成](../tools/pwdb_paths.py) · [离线命令行测试](../tests/pwdb_path_cli.py) · [路径积分与时钟测试](../tests/pwdb_paths.py) · [Charlton 等（2019）](https://doi.org/10.1152/ajpheart.00218.2019)
