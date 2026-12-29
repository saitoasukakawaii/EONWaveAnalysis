# 用正负双频激励检验 Voigt 直管的三阶响应

另见[谐波平衡与时空网格复算](balance-validation.md#直管的频带与参考网格)，将下述 58 例与保留 12、48 阶的周期解比较，并增设 12 组独立时间步和空间网格的时域对照。

在最细网格上，入口速度幅值参数为 $+0.60$ m/s 时，加入[三阶修正](third-order.md)使整拍流量误差从 **1.647% 降到 0.421%**。这个算例比较同一管壁模型的频域摄动解与非线性时域解。它能检查各阶项的实现，实验数据上的表现另见 [37 段硅胶管网](voigt37.md)。

[整拍误差](../validation/voigt-tube.csv) · [各阶增量](../validation/voigt-tube-coefficients.csv) · [频带](../validation/voigt-tube-bands.csv) · [网格与时间步](../validation/voigt-tube-grid.csv)

## 算例

采用 [Alastruey 等（2011）式 5](https://pmc.ncbi.nlm.nih.gov/articles/PMC3278302/) 对应的[平方根管壁关系](voigt37.md#管壁方程)。均匀直管长 24 cm，半径 3 mm，壁厚 0.3 mm，弹性模量 600 kPa，壁黏度 3000 Pa·s，时间常数 5 ms。流体密度为 1060 kg/m³，动力黏度为 0.004 Pa·s。静压 RCR 末端的近端阻力、远端阻力和顺应性依次为 $1.4\times10^8$、$3.5\times10^8$ 和 $4\times10^{-10}$（SI），出口参考压为零。

入口流量 $Q=A_0a[\sin(2\pi t/T)+0.5\sin(8\pi t/T)]$，周期 $T=0.5$ s。正负激励用于分离奇偶阶，零均值流量是为数值验证构造的。EONCardio1D 在 81、159、321、639、1281 个单元上各算 10 拍，每拍步数为单元数的 32 倍。主组 `interior_gradient` 取 $a=\pm0.075,\pm0.15,\pm0.30,\pm0.60$ m/s，另在 639 个单元上将时间步减半。每套网格还在 $+0.30$ m/s 下加入 `zero_gradient` 和纯弹性对照，共 58 例。

在距入口 4、12、20 cm 处逐步核对 $Q=AU$、亚临界条件，并用面积后向差分复核末拍静压。末两拍各场相对差须小于 $10^{-7}$。将末拍终点移到周期起点，不拟合相移。

## 误差与频带

[归档](../validation/voigt-tube-native.csv)保存 $P,Q,A-A_0$ 的直流与第 1 至 48 次谐波复系数。[质量记录](../validation/voigt-tube-quality.csv)保存更高频率的均方根。频域解保留至第 12 次谐波，因此每个场、每个测点的未解析均方值为

$$
R_{>12}^2=R_{>48}^2+2\sum_{h=13}^{48}|\widehat X_h|^2.
$$

整拍相对误差为三处合并的 $L^2$ 误差。直流计一次，正负频率成对计入，上式同时加到误差和参考的平方和中。壁功 $\oint P\,dA$ 的单位为 J/m，时域用梯形积分，频域用谐波求导。纯弹性对照不计算相对壁功误差。

下表取 1281 个单元、`interior_gradient`、$a=+0.60$ m/s。

| 相对误差 | 线性 | 至二阶 | 至三阶 |
|---|---:|---:|---:|
| 静压 | 8.282% | 1.981% | 0.519% |
| 流量 | 6.696% | 1.647% | 0.421% |
| 面积变化 | 6.867% | 1.688% | 0.434% |
| 壁功 | 3.037% | 1.006% | 0.272% |

整拍误差小仍可能掩盖弱频带偏差。第 6、7、9、12 次谐波合并的流量均方根仅占总均方根的 0.707%（`native_pct`），三阶解在该频带的相对误差为 13.49%。

## 分离各阶增量

对保留的 0 至 12 次谐波，记 $O(a)=[X(a)-X(-a)]/2$，$B(a)=[X(a)+X(-a)]/2$。令 $L(a)=[8O(a)-O(2a)]/6$，$C(a)=[O(2a)-2O(a)]/6$。`raw` 取 $L,B,C$，`refined` 用半幅结果消去主导的高阶项，依次取

$$
\frac{32L(a/2)-L(a)}{15},\quad
\frac{16B(a/2)-B(a)}{3},\quad
\frac{32C(a/2)-C(a)}{3}.
$$

这些量包含幅值因子，分别与频域线性解、二阶增量和三阶增量比较。在最细网格上，$a=0.15$ m/s 时三阶增量的静压、流量、面积相对误差依次为 0.141%、0.147%、0.150%。

时域离散和端点处理也会影响对照。在 $+0.30$ m/s 下，主组从 639 加密到 1281 个单元时，前 12 次谐波含直流的流量差为 0.0041%。固定 639 个单元将时间步减半时，流量差为 0.0111%。在最细网格上将时域端点改成 `zero_gradient`，三阶整拍流量误差由 0.0506% 变为 0.1843%。

## 复现

在 EONWaveAnalysis 目录中使用带 NumPy 的 Python 和已编译的 `eon-periodic` 即可复查四张结果表。

```sh
python3 tools/validate_voigt_tube.py build/eon-periodic --check
```

如需从头生成时域参考，使用支持上述黏弹性边界和逐步输出选项的 EONCardio1D，指定两个新目录。原始计算使用的可执行文件见 [SHA-256 记录](../validation/voigt-tube-source.sha256)。

```sh
python3 tools/reference_voigt_tube.py /path/to/HREATS-TFBLAB build/voigt-native
python3 tools/validate_voigt_tube.py build/eon-periodic build/voigt-score --source build/voigt-native --check
```
