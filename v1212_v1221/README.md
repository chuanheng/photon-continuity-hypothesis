# v12.12–v12.21：功效、在线漂移与可操作性降级审计

- [v12.12 联合系统误差下的最小可检效应](v1212_zh.md)
- [v12.13 区组配对对功效的影响](v1213_zh.md)
- [v12.14 AR(1) 漂移下的序贯边界](v1214_zh.md)
- [v12.15 剖面 bootstrap 的有限样本覆盖](v1215_zh.md)
- [v12.16 负控制污染导致的过校正](v1216_zh.md)
- [v12.17 复位交互的重复数—功效关系](v1217_zh.md)
- [v12.18 CUSUM 在线漂移监视](v1218_zh.md)
- [v12.19 稳定事件身份的数据血缘闸门](v1219_zh.md)
- [v12.20 交换对称身份耦合退化为普通内部态耦合](v1220_zh.md)
- [v12.21 核心假设的经验地位降级闸门](v1221_zh.md)

标准方法沿用 [Lan–DeMets alpha spending](https://doi.org/10.1093/biomet/70.3.659)、[Efron bootstrap](https://doi.org/10.1214/aos/1176344552)、[Page CUSUM](https://doi.org/10.1093/biomet/41.1-2.100)、[Lipsitch 等的负控制](https://doi.org/10.1097/EDE.0b013e3181d61eeb)，量子对照采用 [Hong–Ou–Mandel](https://doi.org/10.1103/PhysRevLett.59.2044) 与 [Tichy 的部分可区分玻色子框架](https://doi.org/10.1103/PhysRevA.91.022316)。固定种子121221，全部为数学推导或合成数值。

十轮已完成。最重要的结论是：交换对称“身份耦合”在所列两内部态模型中逐矩阵等同于标准集体内部态耦合；按槽奇耦合反而泄漏到反对称态。由于缺少可访问交换对称独有耦合、对完整普通模型族的正距离和真实重复实验，v12.21 将核心假设标为 `non_empirical_until_new_coupling`，不是宣称假说被逻辑证伪。

[模型](model.py) · [结果](results.json) · [验证](verification.json) · [源码笔记本](reproduce.ipynb) · [内部反方审稿](referee_zh.md) · [修订稿](manuscript_zh.md)
