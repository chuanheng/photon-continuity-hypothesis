# v12.02–v12.11：预注册推断与身份可操作性审计

- [v12.02 配对区组的精确随机化检验](v1202_zh.md)
- [v12.03 多次查看的 alpha 支出](v1203_zh.md)
- [v12.04 nuisance 相位的 profile bootstrap](v1204_zh.md)
- [v12.05 标定—评估数据血缘隔离](v1205_zh.md)
- [v12.06 光谱转移与串扰的联合不确定性](v1206_zh.md)
- [v12.07 相关复位交互的可辨识秩](v1207_zh.md)
- [v12.08 时间前向覆盖与交换性破坏](v1208_zh.md)
- [v12.09 对抗性 nuisance 基扩展](v1209_zh.md)
- [v12.10 负控制通道的共同漂移校正](v1210_zh.md)
- [v12.11 静默身份标签的操作不变性](v1211_zh.md)

原始方法来源：[Fisher, *The Design of Experiments* (1935)](https://books.google.com/books?id=-EsNAQAAIAAJ)、[Lan & DeMets, Biometrika 70, 659 (1983)](https://doi.org/10.1093/biomet/70.3.659)、[Wilks, Ann. Math. Stat. 9, 60 (1938)](https://doi.org/10.1214/aoms/1177732360)、[Efron, Ann. Stat. 7, 1 (1979)](https://doi.org/10.1214/aos/1176344552)。所有数据为固定种子合成数据。

十轮现已完成。联合光谱—串扰包络宽0.06612；完整复位四格秩4，缺格秩3；交换覆盖0.949而漂移未来仅0.8432；加入普通二次谐波后残差降至 $2.2\times10^{-16}$。静默身份标签在标签局域酉下的可访问迹距离为浮点零。所有证据为数学或固定种子合成数值，无真实实验和身份独有预测。

[结果](results.json) · [验证](verification.json) · [源码笔记本](reproduce.ipynb) · [反方审稿](referee_zh.md) · [修订稿](manuscript_zh.md)
