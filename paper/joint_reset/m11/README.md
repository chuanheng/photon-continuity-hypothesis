# M11　完全重置的可操作认证

本轮对应 v13.38–v13.47 十个独立问题。起点为 M10 远端检查点 `43a12f5b1ef98870e8221905f8e01ef4ae3f06de`。目标是检验完全重置声明是否被独立空白、旁路注入、相位随机化、能量闭合和互补测量真正覆盖。

十份报告见 `v1338_zh.md` 至 `v1347_zh.md`，批次索引见 `batch_index_zh.md`，反方审稿见 `referee_zh.md`，修订稿见 `revision_zh.md`。

结论均为标准模型和合成数值。没有真实实验，没有身份专属耦合。环境维数、相干旁路、仪器串扰、延迟日志和测量基盲区都可以制造持久相关。真正可证伪的条件是，经过独立校准的完全重置覆盖全部相关环境后，随机化输入仍出现超出预注册普通模型上界的来源优势。

环境 Linux x86_64，Python 3.12.16，NumPy 2.3.5。主种子 170001，辅助测试种子 170002。

```sh
export OPENBLAS_NUM_THREADS=1
python m11_model.py > results.json
python m11_model.py > /tmp/m11_replay
cmp results.json /tmp/m11_replay
python -m unittest -q test_m11_model
python execute_m11.py
```

以上命令实际退出码均为 0。测试 10 项。笔记本 4 个代码单元由全新 Python 进程逐单元执行。当前执行环境没有 ipykernel，所以没有声称内核执行。没有运行 GitHub Actions。
