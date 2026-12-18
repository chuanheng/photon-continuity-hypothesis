# M7　外部复核请求与停止规则

内部草稿，未发送、未登记。先核查已有记录。没有匹配参考时，可直接回复“未测量”，无须重做主实验。

## 建议交给实验组的英文短函

**Subject — Matched distinguishable reference for the synchronized photonic CNOT**

Dear authors,

I am checking how much of a limit on distinguishability can be inferred from the reported Bell-state fidelities in your synchronized CNOT experiment. The question concerns the data in Fig. 2 and the 1 ns analysis window of arXiv:2505.03960v1.

Did you also measure the same gate with the same logical input and analysis settings while removing exchange interference, for example using a distinguishable auxiliary mode? If so, could you point me to a public record or share aggregate counts for the DH input and the target Φ+ in that control and the synchronized run? The most useful fields would be preselection herald counts, singles, the four detector-pair counts per setting, time-window definitions and any background or efficiency corrections. Unnormalized data for XX, YY and ZZ alone would already help. Please indicate whether changing distinguishability could also change the diagonal transmission or the selection window.

If no such reference run exists, that information alone would clarify the scope of our calculation. No personal or restricted information is needed. This is an independent methodological check. We are not attributing any unreported effect to your apparatus.

Thank you for your time.

## 第一关　核对取数与分母

先读 [Nakav 等公开稿](https://arxiv.org/pdf/2505.03960v1)第 2–3 页、S3–S5。核对正式发表版本的变动。对应顺序按公开稿标注。最低中心值 0.796 针对 Φ−。拟议未来主目标 Φ+ 的中心值为 0.838(7)，不是两者之间择优。不同目标不能挪用对照、窗口、相位或误差。

推荐字段见 [空白 CSV](gate_template.csv)。每行按同一采集块、输入、测量轴和设置汇总，保留暴露时间及随机化说明。原始计数和更正后的数据分别保存。四类符合按冻结的唯一归类规则互斥。单路计数可与符合重叠。记录双击、死时间、饱和、无效硬件门及缺失位的处理。时间戳可在实验组本地保留，以便核对触发与衰减尾部。汇总表不足以自行查证随机化、时序或事后删除。

- T 是正常同步。D 是相同逻辑输入下的可分辨参考。无存储器的数据、不同的时间窗和直接旋转逻辑偏振均不自动满足 D 的定义。若仅有异步数据，先给出两路由对角响应差的可验证上界。
- 对 Su 等的分时数据，请分开提供 E/E、E/L、L/E、L/L 的预告数、符合数、单路谱、相位边界删门表、正交与平行偏振的轮换次序，注明 30% 和 170% 是峰高、面积或拟合值。没有这些说明不得生成伪计数。
- 对 Davidson 等的延迟扫描，请提供每个延迟的有效预告数、触发窗、两个配对条件重叠计数、原始时间差与存储时长分布，以及响应随这些条件的变化。两个条件同时通过只能计一次。不得把 91% 强度轮廓重叠直接用作标签重叠的下限。

## 第二关　能否排除普通误差？

对每个目标分别构造同时覆盖的 T 下界 L 和 D 上界 H。不得把论文括号中的误差直接当作这样的界。对已选样本中任意污染比例的上界 e 和未计入区间的单向系统差上界 b，只有满足下式才称该联合承诺与数据不相容。

$$
L>(1-e)\,\frac{(1+c)H}{1-c+2cH}+e+b .
$$

同一风险不得重复计入，漏掉的相互作用项须统一上界。若校准缺失，输出“无法判定”。若只做灵敏度分析，按中心值反解所需参考下限 $(1-c)F/(1+c-2cF)$。假定 c=0.68 且无误差，Φ− 需要至少 0.42635，Φ+ 需要至少 0.49630。两个数字都是反事实条件。

## 第三关　若需要新采集

[论文第 6–7 节](paper_zh.md)的全门计分是单独的前瞻设计。不能把上述事后中心值检验与之合并。锁定 DH、Φ+、门宽、光学路径、采样和分类脚本、400 万个预告门、赌注 0.009 及 c=0.68。每门在制备后独立公平选择 T/D，独立等概率选择 X/Y/Z 共轴。物理切换不可行时，须更换随机化单位并重推统计量。禁止在看结果后改用另一种判据。

1. 独立保管人管理实测随机分配与盲码。计算组在解盲前冻结日志完整性核查、数据哈希和分析程序。模拟种子不得用于实测分配。提前停止、缺失门或无法还原分母时不作确认结论。不能把无点击删除。
2. 空白保留写读控制光和电子触发，分别阻断两输入，检查暗计数、串扰、余辉和死时间。旁路用与信号模式相配的单臂探针逐一核查 T 与 D 两个路由的非干涉项。独立相位扫描和正交辅助模检验残余相干。预先盲置衰减，保留所有基下的符合率与单路响应。
3. 独立层析校准必须覆盖基选择、光谱、探测不平衡和漂移。按历史分块检查不同存储时间、控制光强及切换次序。旁路无法约束的反馈与共用相干环境须另算。多光子与背景按预告门估计，不可用不同运行条件下的最好指标替换。
4. 误差单位是每门的 $J_T-1.68J_D$。例如给 T 和 D 的读出误差各 0.00003 的绝对界，合计贡献 0.0000804。另给路径转移与剩余相干 0.00006，多对、空白、记忆和其余交互项共 0.0000596，合计 0.0002。上述四个联合块各分配至多 0.00125 失覆盖概率。这些是设计目标。没有标定达到这些界的证据。
5. 在 T 或 D 中，X、Z 同号通过，Y 异号通过。漏检和明确不满足符合条件的门计零。若在冻结检测模型之外出现多击，按事先盲定的规则保留并计入污染界。无法给界则确认无效。保留全部原始记录。

计分器的六个整数按 T 通过、T 未通过的符合、D 通过、D 未通过的符合、T 未符合、D 未符合排列。只在方案和校准均成立时以主文严格界判断。未越线不能认定身份存在。即使越线也只拒绝限定的光学与读出联合承诺。
