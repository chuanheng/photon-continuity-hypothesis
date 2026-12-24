# 外部复算记录　量子开关归一化

Michael Antesberger, Marco Tulio Quintino, Philip Walther & Lee A. Rozema (2023). [Raw data and analysis code for “Higher-order Process Matrix Tomography of a passively-stable Quantum SWITCH”](https://doi.org/10.5281/zenodo.7974799), Zenodo version 1, 2023-05-26，[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)。[论文](https://arxiv.org/abs/2305.19386)。本项目独立转写归一化计算、整理统计量，测试转录了首组八个符合数。无作者背书。

从记录页下载 Higher Order Process Matrix Tomography MATLAB code.zip，5858339 字节。与站点公布的 MD5 a1610b3c1437558900c73de1f4bd6bf3 一致。只读检查 normalizeData.m 与 data 下 SWITCH_ProcessTomo_data_counts_20220825.txt 和 SWITCH_ProcessTomo_data_probs_20220825.txt，未运行下载包内代码或二进制。未复现全套过程层析。

将原 ZIP 保持不变放到本目录并命名 switch.zip。运行 python switch_check.py switch.zip，与 [external.json](external.json) 比较。笔记本也可用环境变量 SWITCH_ZIP 指定绝对路径。无文件时会提示跳过外部复算，本次已执行。仓库不重复分发整个含第三方工具的包。

前 12 列波片角度在两张表中逐行一致。后五列 C0、C1、SH、S0、S1 依次为两路符合、宣告与两路单计数，合计分别为 888194、726936、6528319675、22889642、22728732。首四行八个符合数总计 1038。每四行按两路符合总数除回，各组分母范围 742 至 2345，八个单元格计数为零。按 float64 比较 9216 项最大绝对误差为零，组概率和对 1 的最大误差 2.22×10⁻¹⁶。

单计数提供额外边际约束，但不等于每次独立锁定的入组清单。将时间顺序任意重排，保持各配置计数不变，序贯首达却可能改变。若实验约定每个宣告均入组，仍需时标、去重、窗口、基选择与共同丢失规则来恢复联合记录。这里没有检出异常，也没有评价原论文自身的层析目标。
