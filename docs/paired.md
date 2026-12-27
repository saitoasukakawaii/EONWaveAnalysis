# 双腔开口定位的可辨识性

**粗网格的唯一候选可能离真实位置很远。** 在一个含孔口损失的合成算例中，真实位置为 198 mm。仅有入口压力与一条假腔流量时，线性模型选中了 150 mm，两个留出测点都通过。加入二次压降后有四个位置相容。增加测点能缩小范围，但在 2.4 mm 网格上仍有 12 个相容位置。

![粗网格选择、单元源项和位置加密](../validation/paired.svg)

[Rudenick 等](https://doi.org/10.1371/journal.pone.0170888)用并行腔道模型研究假腔流型、破口和阻力的关联。[Zimmermann 等](https://doi.org/10.1038/s41598-023-49942-0)用体外实验和流固耦合比较入口或出口缩小时的压差和血流。本节的几何、激励、膜片和容差独立设定，只考察数值模型的区分能力。[导管压差复算](tbadflow.md)使用另一组真实体外数据。

## 三套计算各自回答什么

1. [连续线性解](../tools/reference_pair_modes.py)用四维状态的矩阵指数传播压力和轴向流量。以 $d=(1,-1)^T$，$D=\mathrm{diag}(2A_i/\beta_i)+C_sdd^T$，$Z_i=s\rho/A_i+2\pi(m+2)\mu/A_i^2$，则 $p'=-\mathrm{diag}(Z_i)q$，$q'=-sDp$。开口处压力连续，流量跳跃为 $-dd^Tp/R$。它独立检验图模型中的分布膜片离散。
2. [频域图模型](graph-cycle.md)把膜片在每个单元中心集中为 $C_s\Delta x$。保持两端各半段长度。每腔 20、60、100 个单元时，六个基础测点和两个开口对连续线性解的最坏相对 L² 误差为 0.1735%、0.01923%、0.006922%，接近二阶。[逐通道数据](../validation/paired-slices.csv)
3. [非线性时域观测](../examples/paired/README.md)用独立有限体积程序生成。14 拍，后两拍逐通道比较，40 组工况与网格中最大漂移为误差预算的 0.627%。假腔两端封闭，最后一拍假腔储量变化减去净流入，最大绝对偏差为 $1.51\times10^{-18}$ m³ 以内。节点开口以总压连接，单元源项以所在单元的静压差连接，分开评价。

双腔各长 240 mm，近端开口位于 18 mm，真腔出口为 RCR，周期 0.8125 s，每拍流入 9.75 mL。采用可二进制精确表示的周期，以免原生自适应步进在重复周期边界遇到时钟舍入问题。所有模型均用同一激励和负载。观察压力已扣除共同的 8 kPa 基准。[生成参数](../tools/paired_case.py)给出单位和谐波。

## 先固定通道，再比较位置

候选远端位置为 150、174、198、222 mm 或无远端开口，对应 `12、14、16、18、absent`。远端电阻在 $1.1\times10^7$ Pa·s/m³ 的 0.5、1、2 倍取值，单位长度膜片顺应性在 $4\times10^{-9}$ m²/Pa 的相同倍数取值。无远端开口时只扫描顺应性，共 39 种。第二组 39 种增加[孔口二次项](graph-cycle.md)，面积固定为近端 25 mm²、远端 18 mm²，$C_d=0.76$。这些参数是先验假设。15 阶截断与 63 阶对照在名义孔口工况的最大通道变化为预算的 0.307%。[频带比较](../validation/paired-band.csv)

| 布置 | 训练通道 | 198 mm 孔口工况的相容位置，mm |
|---|---|---|
| 仅线性双通道 | 真腔 6 mm 压力、假腔 90 mm 流量 | 150，误判 |
| 联合单通道 | 真腔 6 mm 压力 | 4 处和无远端开口 |
| 联合双通道 | 再加假腔 90 mm 流量 | 150、174、198、222 |
| 联合四通道 | 再加假腔 162、210 mm 流量 | 174、198 |
| 联合五通道 | 再加真腔 180 mm 流量 | 198，共 6 种参数组合 |

每个通道的整拍 RMS 差除以预设预算，压力 20 Pa、流量 0.2 mL/s。训练分数取所有训练通道的最大值。主分析保留分数不超过 1 的全部组合，也保存 0.5 和 2 两种门槛。没有重定时、幅值归一化或对留出数据的再拟合。

- 没有相容候选时标作 `model_mismatch`。多个位置相容时标作 `unresolved`。
- 训练分数最低、再按固定标签排序的代表组合接受留出检验。假腔 114 mm 压力与真腔 234 mm 流量可否决唯一候选，得到 `held_out_mismatch`。留出数据不能打破并列或改选候选。
- `unique_in_grid` 只表示这套离散候选中有一个位置通过。`distal_min_m3` 和 `distal_max_m3` 来自全部训练相容组合，方向从真腔到假腔为正。无远端开口按零计。范围未计入模型外的参数变化。

### 180 mm 测点如何选出

参考[稳健模型区分设计的思想](https://doi.org/10.1214/13-AOS1117)，这里使用有限集合上的最大最小距离。候选测点为两腔、压力或流量、19 个内部单元界面的 76 种组合。加入一个通道后，在所有不同位置的模型对中，先最大化最小通道组距离，并列时最小化距离不超过 2 的对数。距离仍为最大通道归一 RMS，按 Parseval 等式计算。三角不等式保证距离大于 2 的两个模型不可能同时在单位预算内拟合同一观测。

只使用模型预测选点。[20 单元](../validation/paired-design.csv)和[60 单元](../validation/paired-design-fine.csv)模型都选中真腔 180 mm 流量。20 单元的最小距离从 0.429 提高到 1.652，2,376 对比较中允许重叠的对数由 299 降至 94。此处的设计是在看到初步双通道误判后增加的探索步骤，新增 12 个测试工况在选点后单独生成。

## 位置分辨率与误判

[粗网格全表](../validation/paired-selection.csv)包含 40 个观测组、两种模型族、四套通道、三种门槛。以节点开口、每腔 80 单元和单位门槛为例，联合五通道对六个网格内控制工况均选中预设位置或正确识别无远端开口。但真值为 186 mm 的 `between` 也得到唯一的 198 mm。

在约 138 至 234 mm 的窗口内，以 4 mm、2.4 mm 两种间距重新扫描，跳过与流量测点重合的开口，避免在流量不连续处取单个点值。两档有 402 和 690 个候选。`between` 在 [4 mm 网格](../validation/paired-profile.csv)有 7 个相容位置（182 至 206 mm），在 [2.4 mm 网格](../validation/paired-profile-fine.csv)有 12 个（181.2 至 207.6 mm）。均包含真实位置。只保存实际通过的位置，不用两个端点填充中间的空缺。**离散集合不能解释为连续置信区间。**

[另外 12 个独立工况的真值](../validation/paired-challenge-truth.csv)在评分后用于核验。前十个改变开口位置、阻力、膜片顺应性或流量系数。粗网格十次都产生唯一候选，其中仅两次精确命中位置。两档加密后十次均有多个候选，真实位置位于候选的最小值与最大值之间。后两组将远端终端电阻改变 ±8%，在各套网格上均为模型失配。见 [4 mm 结果](../validation/paired-challenge-profile.csv)和 [2.4 mm 结果](../validation/paired-challenge-fine.csv)。

### 带噪声的对照

压力和流量通道分别加入独立直流及 1 到 7 阶正余弦扰动，逐通道调整到指定 RMS。以工况、重复序号和通道确定种子，同一扰动用于两种模型族和嵌套测点。每个工况每个等级重复 32 次。门槛始终为 1。下面六个网格内工况来自节点细网格，`between` 另计，详见[逐工况记录](../validation/paired-noise.csv)。

| 输入与训练模型 | 噪声 / 预算 | 正确 | 错误 | 多解 | 无相容模型 | 留出否决 |
|---|---:|---:|---:|---:|---:|---:|
| 双通道，仅线性 | 0.5 | 52 | 21 | 104 | 2 | 13 |
| 双通道，联合 | 0.5 | 32 | 0 | 160 | 0 | 0 |
| 四通道，联合 | 0.5 | 96 | 0 | 96 | 0 | 0 |
| 五通道，联合 | 0.5 | 192 | 0 | 0 | 0 | 0 |
| 五通道，联合 | 1.0 | 0 | 0 | 0 | 192 | 0 |
| 五通道，联合，仅 `between` | 0.5 | 0 | 32 | 0 | 0 | 0 |

误差预算同时容纳观测噪声和模型偏差。噪声本身已用满预算时，即使真实位置在候选中，也可能全部被拒绝。这里没有估计仪器噪声分布。重复结果只适用于所给激励、网格、候选和噪声构造。

## 为何节点与单元源项分开报告

无附加噪声、单位门槛、五通道时，单元源项的两套网格与所有七种工况都出现模型失配。将 `site16` 的入口激励减至 1%，把净交换体积除以 0.01，再考察小振幅极限。两开口之间的真、假腔沿程阻力分别为 $R_T,R_F$，两个开口阻力为 $R_e,R_d$。点连接的直接电阻回路给出

$$
V=9.75\,{\rm mL}\,\frac{R_T}{R_T+R_F+R_e+R_d}=0.433463\,{\rm mL}.
$$

节点 80 单元为 0.433196 mL，单元源项二阶 100 单元为 0.212272 mL，一阶为 0.147168 mL。[原始计算对照](../validation/paired-coupling.csv)

对一阶的局部差异可做独立估计。忽略开口所在极小邻域内的光滑阻力项，定义 $L=\mathrm{diag}(\rho/A_i)$。取对称正定矩阵 $Z$ 满足 $ZDZ=L$。沿用[线性声学的正、反向特征分解](https://www.clawpack.org/riemann_book/html/Acoustics.html)，令 $w^\pm=(p\pm Zq)/2$。以下推导只针对常系数、静止背景、小扰动、相互分离的点源和一阶 Rusanov 数值通量。

在特征速度 $\lambda$、黏性速度 $a\ge|\lambda|$ 的标量分量上，定常面通量为 $[(\lambda+a)w_j+(\lambda-a)w_{j+1}]/2$。若 $\lambda>0$，向右有界要求源单元右行特征等于右侧远场值。若 $\lambda<0$，向左有界要求其左行特征等于左侧远场值。合并两者，流量跳跃为 $J=q_R-q_L$ 时，源单元压力较两侧共同压力多 $ZJ/2$。故两个开口合计的附加串联阻力为 $d^TZd=4.318\times10^7$ Pa·s/m³。代入回路得 0.147228 mL，与一阶结果相差约 0.04%。这是对一阶点源离散的局部解释。二阶含限幅重构，不能套用此修正。原生求解器和阻力参数均未修改。

## 复算

在项目根目录执行。已包含[半开原生波形和生成方式](../examples/paired/README.md)。以下命令除作图以外只需 Python 标准库。加密扫描会多次启动图求解器。复用模板时须保持程序、配置、网格和频带相同。

```sh
g=build/eon-graph
p=examples/paired
r=results/paired
python3 tools/validate_pair_modes.py "$g" "$r/modes"
python3 tools/validate_paired.py "$g" "$r/main" --challenge "$p/challenge.csv"
python3 tools/design_paired.py "$r/main/candidates" "$r/design.csv"
python3 tools/fit_paired.py "$g" "$p/observations.csv" "$r/fit" --include-orifices --extra q_T@15
python3 tools/fit_paired.py "$g" "$p/observations.csv" "$r/refined" --include-orifices --refinement 3
python3 tools/design_paired.py "$r/refined/candidates" "$r/design-fine.csv" --refinement 3
for n in 3 5; do
  python3 tools/profile_paired.py "$g" "$p/observations.csv" "$r/grid$n" --refinement "$n"
  python3 tools/profile_paired.py "$g" "$p/challenge.csv" "$r/test$n" --refinement "$n" \
    --templates "$r/grid$n/templates.csv"
done
python3 tools/plot_paired.py "$r/paired.svg"
```

`fit_paired.py` 输出每个候选的训练排名和各门槛结论。`validate_paired.py` 检验原生对照、留出否决、频带和噪声，给出 `selection.csv`、`band.csv`、`noise.csv`。`profile_paired.py` 保存可复用的频谱及 `profile.csv`。作图脚本读取项目中保存的验证表，需要 Matplotlib 和中文字体。
