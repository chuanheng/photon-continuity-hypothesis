# M13　跨实验室复现的最小可比数据结构

本轮对应 v13.58–v13.67，研究最低原始字段、时间基准、校准追溯、空白分层、漂移分类、串扰矩阵、旁路相位扫描、负对照、地点随机效应和普通模型剖面残差。

十份独立报告见 `v1358_zh.md` 至 `v1367_zh.md`，批次索引见 `batch_index_zh.md`，反方审稿见 `referee_zh.md`，修订稿见 `revision_zh.md`。

所有结果是合成验证。没有真实跨实验室数据，没有永久光子身份专属耦合。最低数据集的目的，是让普通机制失败可审计，让后续身份独有预测有清晰的输入、误差和排除条件。

环境 Linux x86_64，Python 3.12.16，NumPy 2.3.5。主种子 190001。命令实际退出码均为 0。

```sh
export OPENBLAS_NUM_THREADS=1
python m13_model.py > results.json
python m13_model.py > /tmp/m13_replay
cmp results.json /tmp/m13_replay
python -m unittest -q test_m13_model
python execute_m13.py
```

当前环境没有 ipykernel。笔记本由全新 Python 进程逐单元执行，未声称内核执行。没有运行 GitHub Actions。
