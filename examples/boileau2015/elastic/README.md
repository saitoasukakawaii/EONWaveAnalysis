# 颈总动脉、胸主动脉和主动脉分叉的公开数值对照

[Boileau 等（2015）](https://doi.org/10.1002/cnm.2732)补充数据 [Figshare 1586944 v1](https://doi.org/10.6084/m9.figshare.1586944.v1)，许可为 [CC0 1.0](https://creativecommons.org/publicdomain/zero/1.0/)。这里保留每个模型的入口 Fourier 系数和每个测点的一拍。每张测点表均含原始三维结果和六种一维结果，数值列保留原文件的有效位数。

| 算例 | 原始压缩包 | 入口及测点 | 一维原文件窗口 (s) | 三维本地窗口 (s) |
|---|---|---|---|---|
| B2 颈总动脉 | [Benchmark2_CommonCarotidArtery.zip](https://ndownloader.figshare.com/files/2386680) | [入口](b2-inlet.csv) · [中点、全段压降](b2-mid.csv) | [8.8, 9.9) | [0, 1.1) |
| B3 胸主动脉 | [Benchmark3_UpperThoracicAorta.zip](https://ndownloader.figshare.com/files/2386681) | [入口](b3-inlet.csv) · [中点、全段压降](b3-mid.csv) | [19.045, 20) | [0, 0.955) |
| B4 分叉 | [Benchmark4_AorticBifurcation.zip](https://ndownloader.figshare.com/files/2386682) | [入口](b4-inlet.csv) · [母段中点](b4-AortaMid.csv) · [母段远端](b4-Junction.csv) · [髂动脉中点](b4-IliacMid.csv) | [28.6, 29.7) | [0, 1.1) |

`local_ms` 是从各自窗口起点数起的行号，间隔 1 ms。**同一行不保证对应同一入口相位**。三维波形按本地时钟保留，读取时才使用[时钟约定](../../../docs/elastic.md)。各方法前缀后的 `p_kpa`、`q_ml_s`、`dr_mm`、`dp_kpa` 分别表示静压、流量、相对舒张期的半径变化、入口减出口的全段静压差。压差只在两根直管提供。

入口取自各自的 `inflow.txt`。零次项为均值，其余行为带符号峰值 $a_h$ 和相位 $\phi_h$，流量单位 mL/s。先计算 $a_0+\sum_{h=1}^H a_h\sin(2\pi ht/T+\phi_h)$，再乘 $10^{-6}$ 转到 SI。B3、B4 的外部乘数已经计入表内。

[转换程序](../../../tools/import_elastic.py)只解析数值项，检查谐波编号、原始时间列和文件摘要。可在项目根目录用含三个压缩包的文件夹重建，不需要另行下载即可运行[验证程序](../../../tools/validate_elastic.py)。

```sh
python3 tools/import_elastic.py /path/to/archives results/inputs-elastic
```

| 压缩包 | SHA-256 |
|---|---|
| B2 | `976c9f8575ca68ce68f3edf8c8fbfd2ea2db19158d87f43a12a731905f0c30c1` |
| B3 | `a7017509e77f6f744a9b6bc74ad8e0ec1f5b0944692050daaabc570ea2647c1c` |
| B4 | `31ee70091c8985089945e54ca9b31528ec4b35a1fde96188b008cdb1ba8f9699` |
