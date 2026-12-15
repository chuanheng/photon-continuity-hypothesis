# 联合复位后的历史信号能被普通机制解释到什么程度？

M1 定向文献综述 · 2026-12-15 · [研究基线 9b0f3b7](https://github.com/chuanheng/photon-continuity-hypothesis/commit/9b0f3b7868d64479056654ffc7f17a9cc3968a21)

[原创性对照](novelty_matrix.md) · [可复算例与研究问题](research_questions.md) · [英文写作提纲](paper_outline.md)

## 决策摘要

建议先写方法论文。对输入历史 x∈{0,1}，比较复位后同一预先指定事件在所有启动试次中的概率差 Δ。要回答的问题是，独立校准究竟允许普通装置产生多大的 |Δ|。读出器自身可与材料相关，光路还可留下相干环境。单独标定的平均量无法保证在同一试次中如何配对。优先评估能否用独立监测记录约束这种配对，以及从校准到主测量的变化。

[v13.26](../../v1322_v1331/v1326_zh.md) 给出有共同复位分支时的条件上界。[v13.27](../../v1322_v1331/v1327_zh.md) 的合成空白上界 0.01085 超过目标 0.005。即使无限计数，两种相反相位的联合态也能给出相同计数。本文不把合成目标当作设备规格，没有执行预注册或获得外部数据。

## 如何查找与复核

截至上述日期，英文定向检索，入口为网络学术检索、APS、Quantum、IOP、NIST、PubMed 和 arXiv。按 DOI 或预印本编号合并版本。以下是复查用检索串，按问题筛选原始研究，排除只介绍概念的网页和二次报道。

| 检索串 | 选入理由 |
|---|---|
| optical quantum memory photon storage dark state polaritons | 光学存储对照 |
| quantum memory witness causal break instrument specific Guo Taranto | 过去与未来的条件关联 |
| restricted process tensor limited control White Milz bounds | 操作不完备与过程延拓 |
| incomplete tomography expectation bounds Keith Zambrano imperfect measurements | 统计覆盖、测量误差与优化 |
| SPAM correlations Jackson van Enk detector state correlated drift | 同一试次内的制备与读出相关 |
| measurement misalignment quantum Rosset / Proctor detecting tracking drift | 误差几何和时间依赖 |
| quantum temporal marginal problem | 时序相容性的新近工作 |

下列 15 项为选读集。标作“正文”的条目核对了所列局部推导或实验描述，式号按所链版本。其余按正式刊页、摘要或题录判断范围。没有双人筛选、穷尽式数据库检索或全部引文追踪。遗漏同类工作仍可能改变结论。

## A　物理背景与记忆检验

- **A1** Fleischhauer & Lukin (2002), [Quantum memory for photons: Dark-state polaritons](https://doi.org/10.1103/PhysRevA.65.022314)，刊页。光与原子集体激发之间的存储过程为普通历史信息携带提供物理机制。信息读回本身不确定光子个体身份。
- **A2** Pollock 等 (2018), [Operational Markov Condition for Quantum Processes](https://doi.org/10.1103/PhysRevLett.120.040405)，摘要。以干预检验历史依赖。固定一个末端事件只覆盖少量操作，零差值不能反推整个过程无记忆。
- **A3** Taranto 等 (2019), [Quantum Markov Order](https://doi.org/10.1103/PhysRevLett.122.140401)，摘要。记忆效应依赖操作序列。换复位顺序、等待时间或测量基时，原证书未必适用。
- **A4** Guo 等 (2021), [光子平台的操作相关记忆实验](https://doi.org/10.1103/PhysRevLett.126.230401)，[原稿](https://arxiv.org/abs/2003.14045)。两种共同原因过程演示了不同中间测量阻断历史影响。要区分原文的光子平台实验与本项目尚未实施的吸收装置实验。

## B　受限操作和过程恢复

- **B1** Milz、Pollock、Modi (2018), [有限控制下的开放系统重建](https://doi.org/10.1103/PhysRevA.98.012108)，[正文](https://arxiv.org/pdf/1610.02152)。受限过程张量只对可实施操作张成的空间提供预测。须列出被校准覆盖的操作。
- **B2** Taranto、Pollock、Modi (2021), [Non-Markovian memory strength bounds quantum process recoverability](https://doi.org/10.1038/s41534-021-00481-4)，[正文定理 1、式 11](https://arxiv.org/pdf/1907.12583)。对记忆区间操作落在指定张成空间内的多时刻观测量，恢复误差受记忆强度与展开代价控制。此处目标为两种历史之间的读出差。比较前须说明是否有同一恢复参照及如何估计记忆强度。
- **B3** White 等 (2025), [What can unitary sequences tell us about multi-time physics?](https://doi.org/10.22331/q-2025-04-08-1695)，刊页及过程定界段落。已有受限幺正控制、末端测量和多时刻相关量上下界。复位包含非幺正干预，需检查它能否作为固定过程的一部分吸收，再判断方法差异。
- **B4** Wang、Zhao、Bai (2026), [Quantum Temporal Marginal Problem](https://arxiv.org/abs/2611.02227)，仅预印本摘要。多个时间窗口的局部相容性不足以保证共同因果过程。投稿前重查版本和定理适用条件，本文不依赖其证明。

## C　不完整测量下的认证

- **C1** Keith 等 (2018), [Joint quantum-state and measurement tomography with incomplete measurements](https://doi.org/10.1103/PhysRevA.98.042318)，[NIST 摘要](https://www.nist.gov/publications/joint-quantum-state-and-measurement-tomography-incomplete-measurements)。在线性测量相容的状态集合上优化期望值已有先例。拟合相容集与具有指定覆盖率的置信集要分开。
- **C2** Zambrano 等 (2024), [Certification of quantum state functions under partial information](https://doi.org/10.22331/q-2024-08-16-1442)，[正文式 5、8](https://arxiv.org/pdf/2311.06094)。分别使用观测量约束与联合分布约束。比较样本量时需匹配置信水平、独立性和测量次数。
- **C3** Zambrano、Parella-Dilmé、Acín、Farina (2026), [Certification of quantum properties with imperfect measurements](https://doi.org/10.1088/2058-9565/ae7753)，Quantum Sci. Technol. 11, 035011，2026-06-17 已发表。[原稿式 4–8](https://arxiv.org/pdf/2601.16570) 联合控制有限计数与 POVM 操作距离。上一轮把该文仅列为预印本，现更正。应检查把共同漂移编码为经典寄存器后，现有框架是否已包含候选上界。

## D　制备与读出相关

- **D1** Rosset 等 (2012), [测量基失准与量子层析](https://doi.org/10.1103/PhysRevA.86.062325)，[正文第 II 节](https://arxiv.org/pdf/1203.0911)。测量轴偏转是已知系统误差。Bloch 球夹角须通过设备模型换算，不能直接当作波片角。
- **D2** Jackson & van Enk (2015), [Detecting correlated errors in SPAM tomography](https://doi.org/10.1103/PhysRevA.92.042312)，摘要。制备与测量同时未知时已有相关误差诊断。检验能否发现相关，与估计特定事件偏差上界，需分别比较。
- **D3** McCormick、van Enk、Beck (2017), [光子偏振的环路制备与测量层析](https://doi.org/10.1103/PhysRevA.95.042329)，摘要。已有真实光子实验检测制备与读出相关，论文不能声称首次展示该风险。
- **D4** Proctor 等 (2020), [Detecting and tracking drift in quantum information processors](https://doi.org/10.1038/s41467-020-19074-4)，摘要。时间顺序与漂移诊断应进入对照。无显著时间变化不能保证同一试次内独立。

## 投稿前剩余查新

优先沿 B3、C3、D2、D3 前后向追引，补查带辅助记录的部分辨识、最优耦合和有记忆装置的非独立统计。查找能在完全相同观测约束下复现本文候选界的实现。若能复现，论文应准确归为既有理论的光学应用，并说明实际节省的校准或新增的实验诊断。
