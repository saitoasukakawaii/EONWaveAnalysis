# 九段动脉的变径、工作点与非线性对照

[常截面频域与特征线回放](harmonic-graph.md)检验了两种线性解法。这里另用 EONCardio1D 的非线性有限体积解，依次检查半径和壁模型、平均压力、输入幅值、网格、时间取样与频带。没有使用人体测量，也未拟合求解器输出。

[输入几何和负载](../tests/graph9) · [原生频谱](../validation/native9.csv) · [频域图的比较](../validation/graph9.csv) · [工作点比较](../validation/operating9.csv) · [时间积分核对](../validation/native9-integration.csv)

## 受控输入

原始入口和外压下的收敛、校准与各阶压力、流量、面积差异见[九段动脉归档工况](jcj9.md)。

- 以 EONCardio1D `fcc798a4fb11fbdaa15e1a2d2eb947f101cd438e` 的 `input/jcjWK9/jcjWK9.yaml` 为几何来源。保存连通关系、长度、入口和出口半径、5 组总阻力和顺应性。在此基础上统一指定入口、零外压、零参考压和零流出压，关闭末端调参。原生求解器含本地 Womersley 扩展，见[二进制及输入摘要](../validation/native9-sources.sha256)。原始配置与本试验的驱动及边界设置不同。
- 当未给定弹性模量时，原生 `Artery.cpp` 使用指数半径 $r=r_i(r_o/r_i)^{x/L}$，并按 `include/Artery.h` 的 `getStiffnessCoefficientOlufsen` 取壁刚度。函数形式见 [Olufsen（1999）式 6](https://doi.org/10.1152/ajpheart.1999.276.1.H257)。以下系数明确写进本试验配置，半径用 m，$\rho=1060$ kg/m³，$\sigma=0.5$，$\mu=0.004$ Pa·s。

$$
c_0^2(r)=\frac{1.99925\times10^6\exp(-2252.67r)+86525.1}{2\rho(1-\sigma^2)},\quad
R_p=\min\left(0.9R_{\rm tot},\frac{\rho c_0(r_o)}{\pi r_o^2}\right),\quad R_d=R_{\rm tot}-R_p.
$$

- 所有几何对照保持同一组实际末端阻抗。`projection` 采用旧的线性半径等体积圆柱 $\pi(r_i^2+r_ir_o+r_o^2)/3$ 和统一波速 5 m/s。`cylinder` 采用指数半径等体积圆柱 $\pi(r_o^2-r_i^2)/(2\ln(r_o/r_i))$ 及等效半径处的 $c_0$。`taper` 用实际指数半径，每条动脉划 8 或 16 段对波速线性插值，共 128 片。读数位于原始动脉中点。
- 令 $x=2\pi t/(0.8\,{\rm s})$，$Q_{\rm in}=a(12-8\cos x-3\cos 3x-\cos 7x)$ mL/s，$a=0.1,1,4$。原生入口每拍含端点共 4097 个点。固定九次剖面算 20 拍，Womersley 算 32 拍，两端使用同种摩擦模型。原生计算取 `wellBalancedArtery`、MC 重构、CFL 0.5、`wk3_integration=exponential_mean`，三套奇数单元网格共 211、411、815 个单元。

## 整拍比较

保留最后两拍的中点压力、速度、截面积和流量。校验 $|Q-AU|\le10^{-10}$ m³/s 后采用 $AU$，减少文本流量小数位数的影响。三次样条插值到每拍 1024 个等间隔相位，半开取样。最大相邻拍相对漂移为 $7.85\times10^{-9}$ 以内。

误差为 $\|y_{\rm linear}-y_{\rm native}\|_2/\|y_{\rm native}\|_2$。九个中点和整个末拍共同形成一个向量。AC 先逐点减去时间均值。比较时取 DC、第 1、3、7 谐波及其余谐波的总能量，正频率的非 Nyquist 项计两次。频带以外的原生波动全部计入误差。[独立积分](../tools/audit_graph9.py)在原生非均匀时间步上合成图解，直接梯形积分 18 个算例的全波及 AC 误差，与频域汇总最大相差 $9.14\times10^{-9}$ 以内（比例值），还逐项核对原生日志中的五个 RCR。

下表为 `eon-graph` 在 12 mL/s、815 单元原生参照下的相对 L² 百分数。`projection` 同时改变了材料与几何，单独看变径影响可比较后两种几何。

| 剖面 | 几何 | 压力 | 压力 AC | 流量 | 流量 AC |
|---|---|---:|---:|---:|---:|
| 9 | 旧投影 | 7.7542 | 52.7108 | 25.3505 | 72.8029 |
| 9 | 等体积圆柱 | 0.2481 | 1.6803 | 0.5594 | 1.6064 |
| 9 | 指数半径 | 0.1889 | 1.2822 | 0.1260 | 0.3617 |
| Womersley | 等体积圆柱 | 0.3038 | 2.0566 | 0.7790 | 2.2360 |
| Womersley | 指数半径 | 0.1920 | 1.2971 | 0.1223 | 0.3507 |

## 工作点和余下频率

另用 `eon-periodic` 把指数半径离散为 33 或 129 个等长圆柱，在每片中点重新计算刚度。用参考几何重算时，细网格的四类误差与前述 16 段插值频域图相差不超过 $1.5\times10^{-7}$（比例值）。随后对每种流量分别运行 [`--mean-wall 0`](mean-wall.md)，保持 $R_p,R_d,C$ 固定。两套圆柱网格的各类误差变化不超过 0.00037 个百分点。

表中误差为 129 片、815 单元参照下的 AC 相对 L² 百分数。最后一列为原生压力在输入频带之外的 RMS 除以全部脉动压力 RMS。这是任何仅输出第 1、3、7 谐波的模型在本比较中的下界，可能同时包括原生数值误差和非线性谐波。

| 剖面 | 平均流量 mL/s | 压力，参考 | 压力，更新 | 流量，参考 | 流量，更新 | 压力下界 |
|---|---:|---:|---:|---:|---:|---:|
| 9 | 1.2 | 0.1244 | 0.0212 | 0.0592 | 0.0386 | 0.0069 |
| 9 | 12 | 1.2822 | 0.0791 | 0.3617 | 0.0876 | 0.0669 |
| 9 | 48 | 5.1316 | 0.2784 | 1.3212 | 0.2464 | 0.2414 |
| Womersley | 1.2 | 0.1302 | 0.0089 | 0.0356 | 0.0084 | 0.0070 |
| Womersley | 12 | 1.2971 | 0.0828 | 0.3507 | 0.0734 | 0.0677 |
| Womersley | 48 | 5.1683 | 0.2945 | 1.3311 | 0.2436 | 0.2454 |

这些差值度量相同入口和边界条件下的模型一致性。两种摩擦分别使用各自的原生参照。它们在体外实验的相对表现见[37 段实测对照](boileau37.md)。

## 复算

在项目根目录用内置数据重算两张表。仅需 C++20、CMake 和 Python 标准库。

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=ON
cmake --build build --target eon-graph eon-periodic
python3 tools/validate_graph9.py build/eon-graph results/graph9
python3 tools/validate_operating9.py build/eon-periodic results/operating9
```

可选的原生复算需同级 EONCardio1D 源码、支持两种摩擦的 `HREATS-TFBLAB`、PyYAML、NumPy、SciPy 和约 610 MB 磁盘空间。用 `--input` 可另指定原始 YAML。原生源文件、编译器或依赖变化后请重新记录版本和摘要。

```sh
python3 tools/reference_graph9.py /path/to/HREATS-TFBLAB results/native9
python3 tools/validate_graph9.py build/eon-graph results/recheck9 --reference results/native9/native9.csv
python3 tools/audit_graph9.py results/native9 results/recheck9 results/check9.csv
```
