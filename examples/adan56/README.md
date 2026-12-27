# ADAN56 数值对照数据

[Boileau 等（2015）](https://doi.org/10.1002/cnm.2732)的第六组基准。原始数据由作者以 [CC0 1.0](https://creativecommons.org/publicdomain/zero/1.0/) 许可发布在 [Figshare 1586944 v1](https://doi.org/10.6084/m9.figshare.1586944.v1)。对应文件为 [Benchmark6_ADAN56.zip](https://ndownloader.figshare.com/files/2386684)，SHA-256 为 `d556b5d247e47db79707f5f3bd51934567f6d1b9f784e95d9774f0efb50c5723`。这些波形是计算结果。

| 文件 | 来源、单位及处理 |
|---|---|
| [mesh.csv](mesh.csv) | `mesh.txt` 中的 77 个子段，长度及两端半径由 cm 转为 m。保留原始 ID、节点和名称 |
| [loads.csv](loads.csv) | 同一表中 31 个末端的近端电阻、远端电阻和顺应性。dyn·s/cm⁵ 乘 $10^5$，cm⁵/dyn 乘 $10^{-5}$，得到 SI 单位 |
| [drive.csv](drive.csv) | `inflow.txt` 的 22 个折点，秒及 m³/s。包括周期终点 |
| [FVM](FVM.csv)、[DCG](DCG.csv)、[LCG](LCG.csv)、[FEM](FEM.csv)、[McC](McC.csv)、[STM](STM.csv) | `NumData` 中各算法 `_P.txt`、`_Q.txt` 的第十拍，原时间 $[9,10)$ s，步长 1 ms，改为拍内时间。后 24 列为各子段中点的 kPa 和 mL/s |
| [drift.csv](drift.csv) | 相邻两拍波形差的二范数除以后拍波形二范数。`beat=9` 表示第 8 拍对第 9 拍，`beat=10` 表示第 9 拍对第 10 拍 |

[提取脚本](../../tools/import_adan56.py)按补充文件的列顺序匹配 `1,29,47,5,44,48,13,8,51,10b,53a,54`，并检查名称、末梢、样本和压缩包摘要。未使用沿主动脉的另一组空间快照。要重建这些 CSV，可在 EONWaveAnalysis 目录执行

```sh
python3 tools/import_adan56.py /path/to/Benchmark6_ADAN56.zip results/adan56-input
```

另见[模型、复算和局限](../../docs/adan56.md)。
