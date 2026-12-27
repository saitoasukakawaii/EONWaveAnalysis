# 37 段硅胶管网实验数据

来自 [Boileau 等的补充数据，Figshare 1586944 版本 1](https://doi.org/10.6084/m9.figshare.1586944.v1)，发布于 2015 年 11 月 6 日，许可为 [CC0 1.0](https://creativecommons.org/publicdomain/zero/1.0/)。原始文件为 [Benchmark5_37ArteryNetwork.zip](https://ndownloader.figshare.com/files/2386683)。实验装置见 [Matthys 等（2007）](https://doi.org/10.1016/j.jbiomech.2007.05.027)，测点顺序及比较方法见 [Boileau 等（2015）](https://doi.org/10.1002/cnm.2732)。

| 文件 | 内容与来源 |
|---|---|
| [drive.csv](drive.csv) | `inflow.txt` 中的平均值与 20 项正弦系数，单位 L/min，相位 rad。周期 0.827 s。求解前除以 60000 转为 m³/s |
| [sites.csv](sites.csv) | `time_shifts.txt` 的起始时刻（s）及 `ExpData` 每处样本数。编号对应 [37 段几何表](../alastruey2011/table2.csv) |
| [measured.csv](measured.csv) | 八处压力与流量测量，按当地时间一一配对。保留原始字符串精度、采样长度和顺序，未平移、补齐或滤波。压力 kPa，流量 mL/s |
| [fvm.csv](fvm.csv) | 作者公开的 `NumData/FVM_P.txt` 和 `FVM_Q.txt`，取最后一个完整的入口周期 $[14.059,14.886)$ s。每 1 ms 一点，时间改为周期内秒数。作为独立复评分的数值参照，单位同上 |

`mesh.txt` 的 37 行逐一与几何表核对。第十列数字按 [Alastruey 等（2011）表 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC3278302/) 的 GPa·s/m³ 解释，乘 $10^9$ 得到 SI。原压缩包 README 将该列标作 Pa·s/m³，直接使用会让出口电阻低九个数量级。

复算无需下载。若要自原始压缩包重建这四个 CSV，可在项目根目录执行以下命令，最后一个参数须是新目录。

```sh
python3 tools/import_boileau37.py /path/to/Benchmark5_37ArteryNetwork.zip results/inputs37
```

[转换脚本](../../tools/import_boileau37.py)校验压缩包 SHA-256 为 `164da61d81a290b0f70f35505053bf5208d064ab492a894c17db50e4294120ce`。另见[比较协议、结果和局限](../../docs/boileau37.md)。
