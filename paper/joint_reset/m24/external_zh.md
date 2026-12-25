# M24 外部数据与可复现性

数据来源为 Yigit Erarslan、Josef Hloušek、Julian Gasteiger、Tommaso Faleo、Sebastian Gstir、Gregor Weihs、Robert Keil 的 [Zenodo v1 数据集](https://doi.org/10.5281/zenodo.24628624)，2026-12-16 发布。[论文 v1](https://arxiv.org/html/2612.38624v1) 第 42 条参考文献。数据集早于本周论文公开。此处仅归档本项目计算出的统计摘要，不重发原文件。

从记录页将一个 Peres+Sorkin 文件和六个 Thermal_Crosstalk 文件放在同一目录。目录名可任意。用环境变量 H24 指定目录绝对路径，并设 OPENBLAS_NUM_THREADS=1。运行 python joint.py，或在本目录运行 python -Xfrozen_modules=off ../../../tools/execute_research_notebook.py reproduce.ipynb。依赖见 [verification.json](verification.json)。[提取器](extract.py) 按七个文件各自公布的 MD5 匹配，仅读取指定数据集。无 H24 时使用 [measured.json](measured.json) 的派生摘要，这只能回放后续分析。本次核对使用全部原始文件。M23 的五项汇总来自已核验的上批输出，本次未重新下载其 ZIP。

主文件 Peres+Sorkin_15Mcounts_200s_2s_waiting_time.h5 提供 200 个周期，每周期 8 个配置。核对了每周期排列、时间戳顺序和每配置 15000000 个宣告计数。把 206、207、208 依文件顺序记作 A、B、C。按 0 到 7 的二进制开关码排序，路径位次的整体置换不改变 F 与 κ。逐周期计算原始统计，另做偶然符合扣除对照。SEM 取样本标准差除以周期数平方根，没有对自相关作稳健修正。探索性置换结果不能解释成预注册的证据。

Thermal_Crosstalk_X_from_Y_ABBA.h5 六个有向对各 4 块，每块 4 扫描，共 96 条。使用 commanded_voltage 和 coincidence_sum_for_provisional_fit 独立拟合，顶点保留八位小数。块间 SEM 仅为描述。未重做作者的完整相位标定、探测器非线性反演或系统误差传播。电压不能跨装置替代 g。开关配置级计数不提供本项目 H0/H1 联合复位记录。

[自旋存储期刊论文](https://doi.org/10.1038/s41467-026-80188-2) 的寿命与保真度按期刊摘要核对。未复算其原始数据。示例中的 8% 是人为选择。[延迟回路预印本](https://arxiv.org/abs/2612.33589) 提供普通反馈机制及时间尺度。这里研究的是单脉冲分离时间箱的特例。
