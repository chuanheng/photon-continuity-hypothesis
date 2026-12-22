# M16　校准门能约束主门吗？

沿用 M15 的均匀六态偏振、可信制备和同轴读出。每次入组计同号 C、异号 E 或擦除 N，q=C+E，W=C−2E。独立校准不能仅凭光路清空外推到材料。没有实测、外部复核或身份特有预测。

- [v13.88　材料暗模能躲过六态校准吗？](v1388_zh.md)
- [v13.89　跨门迁移的最坏界何时能取等？](v1389_zh.md)
- [v13.90　稀有成功会耗尽全部校准精度吗？](v1390_zh.md)
- [v13.91　相干残留预算能按概率相加吗？](v1391_zh.md)
- [v13.92　丢弃相位密钥和只隐藏密钥有何不同？](v1392_zh.md)
- [v13.93　补一个相位探针需要多大角度？](v1393_zh.md)
- [v13.94　前后夹测能排除中间的相干回波吗？](v1394_zh.md)
- [v13.95　强度波形是否足够认证模式重叠？](v1395_zh.md)
- [v13.96　有限样本能检出错误的迁移保证吗？](v1396_zh.md)
- [v13.97　校准六态完全一致能识别残留振幅吗？](v1397_zh.md)

[论文修订](manuscript_zh.md) · [内部反方](referee_zh.md) · [盲检方案](protocol_zh.md) · [已执行笔记本](reproduce.ipynb) · [环境及命令](verification.json)

在本目录执行 python transfer.py 和 python -m unittest -q test_transfer。用仓库 tools/execute_research_notebook.py 从新进程执行 reproduce.ipynb。运行依赖和本地回归范围见验证文件。
