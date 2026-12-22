# M17　干涉监测与延迟读出

沿用 M16 可信六态等权输入、同轴偏振和全分母。同号、异号、擦除依次记 C、E、N。辅助控制为二能级，X、Y、Z 是 Pauli 算符。所有数值为合成；未做实测，未发现身份独有预测。

- [v13.98　干涉能否下界未读材料与环境的联合重叠？](v1398_zh.md)
- [v13.99　监测之后再写入标签会怎样？](v1399_zh.md)
- [v14.00　有损筛选会把下限消耗多少？](v1400_zh.md)
- [v14.01　探测器的不对称会不会伪造相干度？](v1401_zh.md)
- [v14.02　多光子污染怎样进入单光子下限？](v1402_zh.md)
- [v14.03　监测样本和主样本允许多少制备差？](v1403_zh.md)
- [v14.04　能否在同一制备上延迟选择控制基？](v1404_zh.md)
- [v14.05　什么条件足以让普通仪器重拟合全部聚合数据？](v1405_zh.md)
- [v14.06　普通标签泄漏能造出看似非物理的扇区吗？](v1406_zh.md)
- [v14.07　怎样对接近边界的数据做一次固定检验？](v1407_zh.md)

[论文修订](manuscript_zh.md) · [内部反方](referee_zh.md) · [盲检方案](protocol_zh.md) · [已执行笔记本](reproduce.ipynb) · [环境及命令](verification.json)

在本目录执行 python bridge.py 和 python -m unittest -q test_bridge。用仓库 tools/execute_research_notebook.py 从新进程执行 reproduce.ipynb。运行依赖和本地回归范围见验证文件。
