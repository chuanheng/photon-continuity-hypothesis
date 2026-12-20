# M12　联合复位的外部复核统计边界

本轮对应 v13.48–v13.57。十份报告把随机化、盲法、独立空白、旁路注入、串扰条件数、样本量、多地点效应、模型距离、序贯停止和负对照分别作为可计算问题。全部结果为合成数值，不是实测证据。

主种子 180001。命令如下，均在本环境实际运行并退出 0。

```sh
export OPENBLAS_NUM_THREADS=1
python m12_model.py > results.json
python m12_model.py > /tmp/m12_replay
cmp results.json /tmp/m12_replay
python -m unittest -q test_m12_model
python execute_m12.py
```

当前执行环境没有 ipykernel。笔记本由全新 Python 进程逐代码单元执行，未声称内核执行。测试 11 项。
