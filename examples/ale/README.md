# 合成双腔的开口积分与复算

本目录只含数值算例的导出表。生成器来自 EONSim 工作区的 `scripts/dissection_case.py`。体素标签、入口速度和材料都是合成输入，未使用患者几何或 TBADFlow 的压力记录。波分析库和下列 CSV 复算都可以脱离三维求解器运行。

## 直接使用

在 EONWaveAnalysis 根目录运行。构建需要 CMake、C++20 编译器。完整表格复算需要 Python 3.10 以上的标准库。`--scipy` 是可选的额外核对。结果写入新目录，已存在的目录不会被覆盖。

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=ON
cmake --build build --config Release --target eon-wave eon-graph
build/eon-wave --opening-ledger examples/ale/extra-steps.csv ports \
  --period .8 --cuts examples/ale/extra-cuts.csv --compare-families --fit-law
python3 tools/replay_ale.py build/eon-wave build/eon-graph ale-replay --check
```

若使用多配置生成器，请把可执行文件路径改为 `build/Release/` 下对应的文件。`ports` 是一次分析的输出。`ale-replay` 重新计算 [validation](../../validation) 中的 `ale-*.csv`。`--check` 逐一检查文件集合、列、行序及数值，标识符和缺失项须一致。复数谱与直接时间求和、功与 BE 惯性损失、非负最小二乘的最优性等检查在生成时另行进行。可选的绘图命令需要 Matplotlib、NumPy 和支持中文的字体。

```sh
python3 tools/plot_ale.py ale-replay ale-replay/ale.svg
```

### 数据范围

| 前缀 | 轨迹 | 开口末拍 | 开口步 | 对照目的 |
|---|---:|---:|---:|---|
| [无前缀](sources.csv) | 19 | 35 | 760 | 已有的 8 种工况，包含粗网格和近端封堵 |
| [extra-](extra-sources.csv) | 16 | 32 | 960 | 4 种工况，厚度方向 1、2 层与 40、20 ms 交叉组合 |
| [time-](time-sources.csv) | 4 | 8 | 640 | 侧支接真腔及改变负载两例，1、2 层，10 ms |
| [order-](order-sources.csv) | 16 | 32 | 640 | 保持几何与全局编号，变动局部顶点次序或稳定化 |
| [local-](local-sources.csv) | 12 | 24 | 480 | 两条小开口基线及五种工况各两级局部加密 |
| 合计 | 67 | 131 | 3480 | 包括重复基线 |

开口步是一个开口的一次接受步。近端封堵只计远端。编号和局部加密试验复用 `extra-` 中的基线，所以比较表的行数可能多于本前缀的记录数。重复计算、同一几何上的两个开口和多种离散不构成独立样本。

`family,case` 标识一条轨迹。在此范围内以 `opening,step` 对齐，`proximal` 和 `distal` 分别是近端和远端。`entry`、`exit` 分别取开口靠真腔、靠假腔的面，两面都以真腔流向假腔为正。体积和功率以列名为准。`phase_s` 是步末时刻相对该拍起点的秒数。查询历史配置的中心坐标时要读取 `cuts.csv`，早期小开口相对主比较存在位置偏移。

| 文件名（省略试验前缀） | 内容 |
|---|---|
| [steps.csv](steps.csv) | 节点支持，流体通量、网格运动量、扫掠量，体积、散度和独立核对差。见[输入格式与方向](../../docs/ale.md) |
| [cuts.csv](cuts.csv) | 瞬时切面面积和均压、压力速度协方差积分、参考位置、末三拍的相邻拍差 |
| [pressure.csv](pressure.csv) | 入口流量、假腔出口流量、同轴 12 对测站的真腔减假腔均压。每个工况每步一行 |
| [energy.csv](energy.csv)、[weak.csv](weak.csv) | 控制体上的机械能、完整节点邻域上的弱形式分量。见[离散方程](../../docs/ale-weak.md) |
| [momentum.csv](momentum.csv) | 破口厚度方向的轴向动量检验。仅有边缘节点的孔省略。编号试验未提取此项 |
| [extra-projection.csv](extra-projection.csv) 等 | 与独立的全域流量检查交叉复核，另存两种守恒恢复值。只供灵敏度分析 |
| [order-checks.csv](order-checks.csv)、[local-checks.csv](local-checks.csv) | 配对关系、度量与场差或网格几何、固定输入的摘要。见[加密试验](../../docs/ale-refinement.md) |
| `sources.csv` | 映射、输入、截面文件和求解器的 SHA-256。`frame_hashes_sha256` 对从 `first` 到 `last` 含两端各流体 VTU 原始字节的 SHA-256 二进制摘要按步序串接，再求一次 SHA-256 |

[复算入口](../../tools/replay_ale.py)还覆盖[整拍图模型](../../docs/ale-graph.md)、[孔口拟合与权重区间](../../docs/ale-law.md)。只核对一部分时可使用以下命令。输出文件和目录同样需要新路径。

```sh
python3 tools/ale_ledger.py examples/ale/steps.csv volume.csv
python3 tools/audit_ale_power.py examples/ale power.csv --prefix extra-
python3 tools/validate_ale_refinement.py --late --out refined --graph build/eon-graph
python3 tools/validate_ale_order.py order.csv
python3 tools/validate_ale_local.py local.csv
python3 tools/validate_ale_spectrum.py build/eon-wave spectrum.csv
python3 tools/validate_ale_law.py build/eon-wave --out fitted --scipy
python3 tools/validate_ale_weights.py weights.csv
```

## 可选的原始三维场复核

本节在 **EONSim 父工作区**运行，需要 EONMesh、EONSim-new 的本地可执行文件 `build/sim/eonsim`、父工程脚本、NumPy 和 meshio 等原工程依赖。三维场不随本目录发布。使用新目录，原始场文件会占用数十 GB。以下是 Bash 命令。

```bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
py="$PWD/.venv/bin/python"
exe="$PWD/build/sim/eonsim"
tools="$PWD/EONWaveAnalysis/tools"
b="$PWD/build/ale-review"
mkdir "$b"
"$py" "$tools/reference_tbad_volumes.py" --momentum "$b/main" \
  build/{tbad2,tbad-fine,tbad-yz,tbad-xyz,tbad-centered,tbad-branch}/*/case
```

上述第一批使用已有的 19 条轨迹，`tbad2` 是本次读取的粗网格目录名，父工程的 `scripts/run-dissection.sh` 将同类工况称为 `tbad`。若重建粗网格，须保留本次的 `family` 名以按键复核。`--momentum` 已包含 `--weak` 和 `--energy`。[积分器](../../tools/reference_tbad_volumes.py)只用 NumPy 和标准库读取 ASCII Tet4 场及映射，独立重建控制体表面。原截面表用于交叉检查、腔内测站波形及跨拍变化。

新计算使用主程序 SHA-256 `07d164b59aa98127602800247d14c924b1bf09a3f8b860089d13927b1d5301db`。19 条既有轨迹的求解器摘要另见 [sources.csv](sources.csv)。程序摘要可能随编译器或依赖改变。新旧档案共有的 7 条轨迹另外核对映射、输入、末拍场及截面表的字节摘要。

```bash
study_grid() {
  local tag="$1" x="$2" n="$3"
  shift 3
  "$py" scripts/dissection_case.py "$b/tbad-$tag" --refinement 2 \
    --x-refinement "$x" --n "$n" --beats 5 --centered --cases "$@"
  "$py" scripts/audit-dissection.py "$b/tbad-$tag" "$b/verify-$tag" --cases "$@"
}
for axis in yz xyz; do
  x=1
  if [[ "$axis" == xyz ]]; then x=2; fi
  study_grid "$axis-check" "$x" 20 reference side_false side_true true_branch
  study_grid "$axis-time" "$x" 40 reference side_false side_true true_branch
  study_grid "$axis-80" "$x" 80 true_branch side_true
done
study_grid small 1 20 small_proximal small_distal
"$py" "$tools/reference_tbad_volumes.py" --momentum "$b/extra" \
  "$b"/tbad-{yz-check,xyz-check,yz-time,xyz-time}/*/case
"$py" "$tools/reference_tbad_volumes.py" --momentum "$b/time" "$b"/tbad-{xyz,yz}-80/*/case
for tag in extra time; do
  "$py" "$tools/reference_ale_projection.py" "$b/$tag/steps.csv" "$b" "$b/$tag/projection.csv"
done
```

### 局部加密

[网格工具](../../tools/refine_ale_cut.py)读取初始网格和标签。每一级从同一个基线独立生成。连带的腔内单元需一起剖分，外壁和入出口三角形固定。

```bash
for name in true_branch small_proximal side_true reference small_distal; do
  base=yz-check
  hole=distal
  if [[ "$name" == small_* ]]; then base=small; fi
  if [[ "$name" == small_proximal ]]; then hole=proximal; fi
  for level in 1 2; do
    out="$b/tbad-local$level/$name/case"
    PYTHONPATH=scripts "$py" "$tools/refine_ale_cut.py" \
      "$b/tbad-$base/$name/case" "$out" "$hole" "$level"
    (cd "$out" && "$exe" -case experiment.json >tbad.log 2>&1)
  done
done
for tag in local1 local2; do
  "$py" scripts/audit-dissection.py "$b/tbad-$tag" "$b/verify-$tag" \
    --cases true_branch small_proximal side_true reference small_distal
done
PYTHONPATH=EONMesh "$py" "$tools/validate_ale_local.py" --native "$b" "$b/local"
```

### 局部编号

`svfsi_vms` 的四种置换直接用原程序计算。`regular_tet` 也使用原程序。`symmetric_vms` 使用下述配对的临时编译版本。该程序只用于控制变量试验。先在独立构建目录按原工程的编译、链接设置准备 `$b/metric/eonsim`。本次使用 macOS arm64 通用自动微分路径，禁用 `EONSIM_VMS_PACK4`。

```bash
mkdir "$b/metric"
"$py" "$tools/ale_metric_control.py" EONSim-new/src/physics/fsi_element.cpp \
  "$b/metric/fsi_element.cpp"
```

[生成脚本](../../tools/ale_metric_control.py)限定输入源码的 SHA-256，只改动临时副本。用原工程 `fsi_element.cpp` 的编译参数加 `-DEONSIM_VMS_PACK4=0` 生成该副本的目标文件，将其放在原静态核心库之前链接 `verify_fsi_element` 和 `eonsim`。先运行前者检查残差和切线，再使用后者。本次临时程序 SHA-256 为 `36ef06f3e85db6e406cb6680280ad0fc59fe9f8df1e6a3866e5617e0a622cf59`。

```bash
for name in true_branch reference; do
  for kind in cycle v0 v1 v2 regular-original regular-v0 symmetric-original symmetric-v0; do
    out="$b/relabel-$kind/$name/case"
    solver="$exe"
    opts=()
    case "$kind" in
      regular-*) opts=(--regular) ;;
      symmetric-*) solver="$b/metric/eonsim"
                    opts=(--symmetric-vms "$solver") ;;
    esac
    PYTHONPATH=EONMesh "$py" "$tools/relabel_ale.py" \
      "$b/tbad-yz-check/$name/case" "$out" "${kind#*-}" "${opts[@]}"
    (cd "$out" && "$solver" -case experiment.json >tbad.log 2>&1)
  done
done
PYTHONPATH=EONMesh "$py" "$tools/reference_ale_order.py" "$b" "$b/order"
```

将 `$b/main` 内同名 CSV 与无前缀数据比较。其余 `$b/extra`、`$b/time`、`$b/local`、`$b/order` 内各文件名加相应前缀即可匹配本目录。若平台、编译参数或求解器版本不同，先核对三维输入和离散方法，再比较物理量。
