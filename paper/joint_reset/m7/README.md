# M7　存储后的来源标签能否被实验排除？

2026-12-18 · [起始提交 27ee338](https://github.com/chuanheng/photon-continuity-hypothesis/commit/27ee33821077be47a01a36f55d0ad5527c2cb3a2) · 论文工作稿，未投稿、未注册、未做独立实验，未对外发函。

[中文 PDF](paper_zh.pdf) · [English PDF](paper_en.pdf) · [中文源稿](paper_zh.md) · [English source](paper_en.md) · [外部复核请求、英文函及停止规则](external_check.md) · [空白数据表](gate_template.csv) · [内部审稿及修订](referee_zh.md) · [已执行笔记本](reproduce_m7.ipynb)

**结论**　在独立标签、光路不擦除标签、两路由参考可分离、无未建模探测偏差的条件下，完美可读的来源标签使输出贝尔态保真度至多 50%。已有实验的中心值为 79.6%–83.8%。若只承诺 80% 回答且回答中 90% 正确，上限为 84%，不能凭这组中心值排除。现有信息尚不能独立认证这些条件。身份永久存在本身仍未决。

## 证据和复核次序

- [公开汇总量](published.json) 由原文转录。[Su 等正式刊页](https://doi.org/10.1088/0256-307X/38/9/094202)图 3(b,d) 正文及[预印本](https://arxiv.org/pdf/2107.08742)均给出近似对比。没有把近似比值转换成整数计数。相同增益不足以解释相反变化，时间选择与不等增益仍可改变结论。
- [Davidson 等](https://doi.org/10.1103/PhysRevLett.131.033601)图 3(b) 及[补充资料 S5–S6](https://arxiv.org/pdf/2302.09508)用于审查门窗、误差定义与强度轮廓。该实验不提供受控非门的匹配参考。其数字只保留为来源记录，没有纳入数值合并。
- [Nakav 等正式刊页](https://doi.org/10.1103/c318-t2vn)核对题录，数字来自[公开稿 v1](https://arxiv.org/pdf/2505.03960v1)第 2–3 页和 S3–S5。未核实终刊每个数值与 v1 完全一致。公开稿的 0.79(2) 与 0.90(2) 对应不同的门宽。本文只在 1 ns 的语境中使用后者，未据此认证真实标签重叠。
- 用标题、作者、HOM、quantum memory、raw data、dataset 等检索期刊、arXiv 及网页索引中的 Zenodo、Figshare、OSF、GitHub 等记录。本次未找到以上三组实验可直接下载并同时满足预告分母、设置、符合、匹配校准要求的记录。没有证明这些数据不存在。[另一项双存储器实验](https://doi.org/10.1038/s41534-024-00803-2)在数据声明中要求索取，且采用单光子水平脉冲，未并入本研究。
- 后续应先核对同装置 DH 输入、Φ+ 目标、相同分析设置的可分辨参考和分母。在没有额外误差时，解释该目标的 0.838 要求参考保真度至少约 0.49630，解释另一目标 Φ− 的 0.796 则要求至少约 0.42635。各自需要独立的参考。未取得外部记录前，不把上限计算升级为经验排除。

## 数值复现

[主模型](audit_m7.py) · [结果](results.json) · [单测](test_m7.py) · [前瞻计分器](score_m7.py) · [笔记本执行器](execute_m7.py) · [PDF 构建](render.py)

在本目录副本中执行。测试环境为 Linux x86_64、Python 3.12.16、NumPy 2.3.5、SciPy 1.17.0、IPython 9.19.1、ipykernel 7.4.0、nbformat 5.10.4。旧回归另用 CVXPY 1.9.4、Clarabel 0.11.1 等父目录依赖。排版用 Pandoc 3.1.11.1、typst 0.15.2、Inter、Libertinus Serif 和 Noto CJK 字体。

~~~sh
python -m pip install numpy==2.3.5 scipy==1.17.0 ipython==9.19.1 ipykernel==7.4.0 nbformat==5.10.4 typst==0.15.2
export OPENBLAS_NUM_THREADS=1
python audit_m7.py > /tmp/replay7
cmp /tmp/replay7 results.json
python -m unittest -q test_m7
python score_m7.py 20000 2000 20000 20000 1978000 1960000
python execute_m7.py
python render.py
cd ..
PYTHONPATH=m4:m5:m6:m7 python -m unittest -q test_audit_m21 test_bounds_m23 test_angles_m24 test_proof_m31 test_figures_m32 test_compare_m33 test_m4 test_m5 test_m6 test_m7
~~~

同环境下笔记本比较全量 JSON，其他平台可检查版本字段与浮点容差后分别验证。主种子 150701，附加随机测试使用 150702–150705。前瞻计分器例子使用合成整数，示例对数值 17.52031，阈值 5.29832。不得把中心值作为门计数输入。

## 实际运行和异常

- 远端论文目录 79 个基准文件逐一比对 Git 对象。最初 M6 回放缺 CVXPY，安装依赖后 M6 重放与原记录逐字节相同，20 项测试通过。M7 最终模型、第二次重放、cmp、20 项单测、计分器、笔记本、排版和合并 128 项测试均退出 0。128 已包含两组各 20 项。未运行全仓库或 GitHub Actions。
- 新 Python 进程内核从头运行 5 个代码单元。首轮打印数据来源时将 scope 字符串误当成条目，已修复后重启并完成全部断言。受限环境提示本地网络接口枚举失败、冻结调试模块和内核关闭时后台任务取消，数值结果和测试均已收齐。排版已修正数学字体指令，检查两种 PDF 均为六页。
- 5000 组随机复振幅的显式环境与路由模型最大矩阵元误差小于 2.781×10⁻¹⁷。未发现超过 10⁻¹² 容差的界违反。偏振选择反例对目标白噪声模型的最大条件概率差为 5.56×10⁻¹⁷ 以内。数值支持实现检查，代数推导见论文。
- 每个合成场景 20,000 次。共同收集率 9%，系数 0.009，400 万门，重叠 0.90 下越线 19,743 次，重叠 0.68 下 0 次。200 万门对应 16,215 次和 0 次。失败的早期方案也保留。零次不能推出零风险。没有把模拟功效视为装置功效。

M7 沿用 M6 的论文工作线，不占用批次版本。完整版本仍为 v13.21，部分检查点至 v13.27，首个未完成 v13.28，保留 research_state.json。未更改 M4 盲题。
