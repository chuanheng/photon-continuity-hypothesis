# M15 · 跨装置一致性与相干残留

[工作论文修订稿](manuscript_zh.md) · [独立复核草案](protocol_zh.md) · [内部审稿](referee_zh.md) · [旧批次证据更正](audit_zh.md)

基准 [71cf841](https://github.com/chuanheng/photon-continuity-hypothesis/commit/71cf84130ac536a79e9e06c3b9866781cb67bb26)。合成研究，未正式预注册。光场清空且两台设备读回相同偏振衰减系数，普通量子记忆仍能精确重现。主要可复核内容是对残留预算的条件性紧界。

|独立报告|操作问题|数值入口|
|---|---|---|
|[v13.78](v1378_zh.md)|共同坐标旋转与输出错位|frames|
|[v13.79](v1379_zh.md)|偏振滤波和接受规则泄露|filtering|
|[v13.80](v1380_zh.md)|测量再制备主路上的相干振幅上限|stress|
|[v13.81](v1381_zh.md)|分支正交、四相随机和锁相|phases|
|[v13.82](v1382_zh.md)|两个监测口的最坏叠加|monitor|
|[v13.83](v1383_zh.md)|效率与串扰共同漂移|detector|
|[v13.84](v1384_zh.md)|放开损耗的全局重拟合|profile、coverage|
|[v13.85](v1385_zh.md)|八维普通光物质通道|storage、alias|
|[v13.86](v1386_zh.md)|两个地点重复排除过小预算|trials.high|
|[v13.87](v1387_zh.md)|拒绝最低传递承诺|cost、trials.low|

## 可复现资料

[模型](model.py) · [数值](results.json) · [已执行笔记本](reproduce.ipynb) · [单测](test_model.py) · [合成计数](counts.json) · [独立计分](review.py) · [环境与运行](verification.json)

Linux x86_64，Python 3.12.16，NumPy 2.3.5，SciPy 1.17.0。临时安装 ipykernel 7.4.0、nbformat 5.11.1、IPython 9.19.1。主种子 210015，盲例 210016，测试另用 210017–210019。两种情形各两地，每地 120000 门。进入本目录副本，保留仓库层级，在已安装依赖的环境执行。笔记本写回副本。逐字节匹配仅针对同环境。

~~~sh
export OPENBLAS_NUM_THREADS=1
export PYTHONPATH=.
python model.py > /tmp/m15check
cmp results.json /tmp/m15check
python -m unittest -q test_model
python review.py counts.json
python -Xfrozen_modules=off ../../../tools/execute_research_notebook.py reproduce.ipynb
cd ..
PYTHONPATH=m10:m11:m12:m13:m14:m15 python -m unittest -q test_m10_model test_m11_model test_m12_model test_m13_model test_m14_model test_model
~~~

旧内核补跑从论文父目录逐个进入 m10 到 m14，使用相同的根目录执行器，文件名改为 reproduce_m10.ipynb 等。独立计分器只需 Python 标准库。回归共 70 项，包含 M15 的 19 项。未跑全仓库和 GitHub Actions。证据层级和失效条件见各单篇及复核草案。
