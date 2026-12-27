# 0.4 频域网络阻抗和多次反射

## 使用方法

```sh
python3 examples/pulse.py > build/pulse.csv
./build/eon-wave examples/rcr_tree.csv build/pulse.csv network-results \
    --rcr left 1e7 8e7 1e-8 --bins 32
```

示例沿用合成双峰信号，展示模型与观测之间的差异。示例波形没有按此 RCR 负载生成，误差不应期望为零。精确匹配测试见 [独立传递矩阵算例](../tests/network.py)。

- 全部叶节点使用固定正电阻时启用 `--network`。使用 `--rcr ID Rp Rd C` 自动开启网络计算，可以为多个叶节点重复指定。近端电阻 Rp 非负，远端电阻 Rd 和顺应性 C 为正，单位依次为 Pa·s/m³、Pa·s/m³、m³/Pa。
- 使用 RCR 的节点须将拓扑表的末端电阻栏留空。网络模式要求所有叶节点明确给定负载，不允许内部节点、重复或未知的负载。未启用网络模式时原有输入仍可使用。
- `--rc` 单独指定时域储库压力参数，和末端 RCR 可分别配置。原有 `sources.csv` 仅按静态负载预测首回波。频率相关的首回波见 `network.csv`。
- C++ 调用方可使用 [network_spectrum](../include/eonwave/impedance.hpp) 直接传入任意非负频率列表，无需测量信号。命令行沿用输入信号的 DFT 频点。

## 递推公式

采用线性、无损、均匀管段和固定实波速。给定角频率 $\omega=2\pi f$，叶节点三元 Windkessel 的增量阻抗为

$$Z_L=R_p+\frac{R_d}{1+i\omega R_d C}.$$

在每个管段末端以 $Z_i$ 表示所有下游支路的等效负载。由叶节点向根部递推，$H_i=\exp(-i\omega L_i/c_i)$，$Z_{ci}=\rho c_i/A_i$。

$$\Gamma_i=\frac{Z_i-Z_{ci}}{Z_i+Z_{ci}},\quad
g_i=H_i^2\Gamma_i,\quad
Z_{parent}=\left(\sum_i\frac{1-g_i}{Z_{ci}(1+g_i)}\right)^{-1}.$$

该表达式保留往返相位，直接求解稳态谐波响应，无需设置反射次数。令根部入射压力为 1，沿树向下计算入射增益 $F_i=H_i P_{parent}/(1+g_i)$ 和总压增益 $P_i=F_i(1+\Gamma_i)$。

| 输出 | 定义 |
|---|---|
| network.csv 的 z、gamma | 站点处向下游看的复阻抗和复压力反射系数，站点位于入边末端 |
| pressure_gain | 站点总压相对根部入射压力的复增益 |
| first | 此处单次反射回到根部的复系数，包含沿途分叉正向和返程透射、往返延迟 |
| sensitivity | 根部反射对该处等效反射系数的复导数 $F_i^2 Z_{c,root}/Z_{ci}$，其相位使用复平方 |
| z_error_abs、gamma_error_abs | 实测与模型复数之差的模。直流、缺测或无有效谱时留空 |
| gamma_phase_error_rad | 实测反射相位减模型反射相位，折回到正负 π 内。任一模值不超过 1e-12 时留空 |
| reflections.csv | 根部全响应 total、各位置首回波的复数和 first，以及两者之差 higher |

复数列分别给出实部、虚部、幅值和弧度相角。首回波使用裸分叉反射系数及各叶节点的频变反射系数。高阶项含多次散射的相干叠加，不能直接用两个幅值相减。灵敏度表示其余条件固定时的局部响应，不能作为各支路的贡献百分比。根部上游的泵源再反射、环路、黏弹性耗散与未知负载反演均未纳入本模型。

## 验证

独立测试用正弦、余弦构造压力和流量传递矩阵。0–10 Hz 的 11 个频点包括 5 Hz 四分之一波长工况。测试验证分叉压力连续、流量守恒、首回波相位、高阶残差和中心差分灵敏度。另使用 1、5、10 Hz 合成实信号检验 DFT 到模型残差的完整路径。固定电阻示例的根部直流反射为 0.2，RCR 示例为 0.2141652614。仅对合成网络完成数值验证。
