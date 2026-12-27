# 用平均压力确定线性化工作点

输入截面对应的压力与运行平均压力可能相差很大。`eon-periodic` 和 `eon-infer` 支持以下三种处理。默认保持输入截面和波速。压力参数以 Pa 为单位，与输入的流出压 `--pout` 使用同一零点。

| 选项 | 处理 |
|---|---|
| 省略 | 将输入面积视为当地周期平均值 |
| `--wall-reference PA` | 在输入几何上算一次 DC 压力，更新一次面积与切线波速，保留原反演流程 |
| `--mean-wall PA` | 固定入口平均流量、末端负载和管壁时间常数，交替更新 DC 压力和几何直到半径自洽 |

后两者互斥。`PA` 是输入几何的参考压 $P_0$。若给出的截面已是工作状态下的几何，再做更新会重复计入膨胀。此处使用所有段共用的参考压。`--pout` 表示末梢下游压力，单独设置。

## 公式和收敛

由 [Alastruey 等（2011）式 5](https://pmc.ncbi.nlm.nih.gov/articles/PMC3278302/) 的平方根管壁关系得

$$
P-P_0=\frac{\beta}{A_0}(\sqrt A-\sqrt{A_0})+
       \frac{\Gamma}{A_0\sqrt A}\frac{\partial A}{\partial t},\qquad
c_0^2=\frac{\beta}{2\rho\sqrt{A_0}} .
$$

将周期平均状态近似为稳态。用每段**中点**压力 $\bar P$ 计算目标半径比 $s_{\rm target}$，再计算新面积及切线波速。弹性项及黏性项在该状态均含相同的 $1/\sqrt A$，故两者的线性化时间常数之比保持不变。

$$
s_{\rm target}=1+\frac{\bar P-P_0}{2\rho c_0^2},\qquad
A_*=A_0s^2,\qquad c_*^2=\frac{A_*}{\rho}\frac{dP_{\rm el}}{dA}\bigg|_{A_*}=c_0^2 s,\qquad
\tau=\frac{2\Gamma}{\beta}.
$$

每次都从原始 $A_0,c_0$ 计算。初值 $s=1$，最大相对残差 $\max |s_{\rm target}-s|/s$ 不超过 $10^{-11}$ 时结束。默认直接更新，残差增加时将松弛系数减半，下限 1/8。遇到非正目标半径、无效数值或 128 次更新后仍未收敛会报错。此迭代和阈值属于项目的数值实现。它忽略瞬时面积波动引起的二阶均值修正，不能替代全非线性时域计算。

## 复算与复用

```sh
d=examples/alastruey2009
python3 "$d/inflow.py" > build/q.csv
build/eon-periodic "$d/arteries.csv" "$d/loads.csv" build/q.csv results/loaded \
  --rho 1050 --resistance total --mu .004 --mean-wall 10000 --area --bins 40
build/eon-periodic results/loaded/operating-tree.csv results/loaded/baseline.csv build/q.csv results/frozen \
  --rho 1050 --resistance explicit --mu .004 --area --bins 40
```

两次计算应产生相同的 `harmonics.csv`。第一条求解命令的 10000 Pa 为本例假设。`total` 或 `distal` 模式先用输入几何计算 $R_p=\rho c_0/A_0$，此后锁定该实际电阻。不要用修正几何再生成一个不同的 $R_p$。纯电阻负载重放时继续使用 `--resistance pure`。

- `operating.csv` 保存各段的面积、切线波速和参考压。`equilibrium.csv` 保存更新次数、最终几何下的中点压力、当前与目标半径比及全网最大残差。单次模式也报告更新后的残差。
- `operating-tree.csv` 保存原节点和修正几何，`baseline.csv` 保存原负载。重放这些文件应省略两种工作点选项，同时保留 `--rho`、`--pout`、`--mu`、`--profile` 和管壁参数。
- `--area` 以修正后面积为平均值。`matched.csv` 和 `matched_ac.csv` 使用与实际负载解相同的几何，便于隔离负载改变。其 DC 压力另行计算，未为两个控制组重新求工作点。
- `eon-infer` 只用基线拍的入口流量和基线负载确定工作点，第二拍及所有待比较负载使用同一几何。`--design` 使用设计入口，单出口、`--pair`、`--sparse` 采用相同约定。导出的 `estimated.csv` 应与 `operating-tree.csv` 配合。若真实条件改变了平均面积，反演残差中可能含有工作点误差。
- 公开 C++ 接口 [linearize_mean_wall](../include/eonwave/periodic.hpp) 修改传入树的几何。运行失败时保留原始树。需要多种工况时从同一原始几何分别开始。

## 未匹配近端电阻的时域回放

`--cycles` 仍要求无流体黏性、弹性管壁、RCR 末端及零起始流量。修改波速后，原 $R_p$ 往往与修正后的特征阻抗 $Z_c$ 不同。[时域实现](../src/transient.cpp)允许 $R_p\ge0$。相对流出压，令 $F$ 为到达末梢的前向压力，$p_c$ 为电容压力，由 $P=2F-Z_c Q=p_c+R_pQ$ 得

$$
Q=\frac{2F-p_c}{Z_c+R_p},\qquad C\dot p_c=Q-p_c/R_d,\qquad
P-F=\frac{R_p-Z_c}{R_p+Z_c}F+\frac{Z_c}{R_p+Z_c}p_c.
$$

在固定流出压时按每步线性变化的 $F$ 解析积分，闭环静脉端仍采用后向 Euler。该式与[三元件负载的反射谱](rcr-tracking.md)一致。$R_p=0$ 时高频反射系数接近 −1，启动短波可维持许多拍。检查 `startup.csv` 时还应将 `driven.csv` 与周期解的整拍波形核对。

[解析测试](../tests/operating.cpp)独立二分求解黏性单管的静态方程，另对 $R_p/Z_c=0,0.4,1,4$ 核对斜坡首返、稳态整拍、分数时延及闭环容积守恒。前两拍用平滑包络启动，取第 24 拍比较压力、流量和末梢流量的归一化最大误差。200 点加至 800 点时四组误差均约缩小 16 倍。[命令行测试](../tests/operating.py)覆盖负载重放、共同压力平移、工作点与反演一致性。另见[八处硅胶实验对照](boileau37.md)。
