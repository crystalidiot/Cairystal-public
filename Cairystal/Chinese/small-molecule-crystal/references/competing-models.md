# 多种解释都成立时 / Competing explanations

在同一轮写清楚两种解释，保留较简单的模型作对照。先选一个两种解释会给出不同预期的观测，再决定是否增加参数。下表用于已有歧义的位点，常规结构可直接沿主线继续。

| 当前现象和两种解释 | 能区分它们的对照 | 何时结束这项试验 |
|---|---|---|
| 链末端椭球拉长。单位置热运动或两个可分辨的构象？ | 在相同反射、WGHT 和温度下保留单位置模型。用 `density-disorder` 对照有局部峰支持的分裂片段；同时查两个分支的连接、ADP、正负残差和增加的参数。 | 两位置塌到一起、次要组分到边界或出现非正定 ADP 时，回看单位置对照和局部密度。化学判断优先于 R1 排名。 |
| 两套位置都能精修。数据是否约束了占有率，还是结果依赖起点或热参数？ | 对可支持的一般位置互补模型，用 `repair-plan` 的 `occupancy_stability` 换起点。工具比较实际 HKL 和起始指令、最终比例、每个 PART 的 RMSD、偏移最大的位点及不同起点的局部 A/B。必要时用 `parameter-correlations` 看占有率与 ADP 的相关。 | 起点重复、分支换标签或未收敛时先解决可比性。数值和局部表现重现时结束重启，回到化学和密度复核。 |
| 接上 DFIX、SIMU 等限制后键形改善。改善有衍射支持，还是限制主导？ | 用 `restraint-strength` 或对应的 `repair-plan` 只放宽一个限制的标准差，保持目标与原子清单。比较本地差值密度、几何、ADP 与 LST 中限制的偏离。 | 若合理形状只在很紧的限制下存在，说明哪些几何量依赖假设，保留原对照和不确定性。 |
| 孔内有弱密度。可辨识的客体、主体漏建或弥散溶剂？ | 固定主体对照，先看与骨架的连续性及电荷、位点对称性、溶剂信息。只有离散峰和局部几何都支持时才试显式客体。主体已核实且客体无法逐原子定位时，沿授权的 SQUEEZE 对照，保留 FAB。 | 可确认孔洞中存在散射而身份未定时，分别报告主体、孔内贡献及未知项。单样本的差值图保留模型相位偏差。 |
| 重原子附近有峰，或反射异常。原因是局部错位、吸收/尺度误差，还是孪晶？ | 核对峰谷相对重原子的位置、不同重位点是否重复、反射偏差是否集中在某强度或分辨率段。局部信号回到原子模型，有具体孪晶迹象时使用 `twin-quick`。比较输出会指出 OMIT、拟合反射数或 FAB 有何变化。 | 只有积分或校正信息能区分剩余解释时，注明需要的原始数据；不把更低的 R 当作已定位原因。 |
| O/N 附近的氢有两个合理位置。是质子位置不同，还是母原子指认有误？ | 先核对两个候选的价态、相邻键长和整体电荷；在同一 PART 及相容的对称邻居中比较供受体方向、短接触及未加该氢时的差值密度。 | 几何放置的氢须注明依据。两解都符合现有数据时，保留质子位置未定的结论；有良好氢键几何本身不足以决定质子化状态。 |

按片段给出结论。例如主体键连清楚、孔内散射可辨、客体身份待定，这三项可以同时成立。把“从差值峰找到”“按几何放置”“仅为待检验假设”明确区分开。[结构分区验证 skill](https://github.com/GPTomics/bioSkills/blob/main/structural-biology/structure-validation/SKILL.md) · [结构准备和氢键环境 skill](https://github.com/GPTomics/bioSkills/blob/main/structural-biology/structure-preparation/SKILL.md)

For an ambiguous site, state competing models and the observation that would distinguish them. Hold the simple control and fitted observations fixed. Inspect local signed density, chemistry, ADPs and parameter cost, including restraint sensitivity where relevant. In a supported occupancy restart, inspect final populations **and** the largest individual site movement, per-PART RMSD and start-dependent alerts. A repeated minimum establishes conditional reproducibility. It leaves the fragment's identity and the possibility of another minimum open. Compare a discrete guest with the host-only model before a separately authorized diffuse-solvent mask. When the available observations cannot discriminate, retain the alternatives and name the missing measurement.

The source methods use different data and likelihood models. Cairystal uses its own SHELXL and local validation records. The transfer concerns the choice of controls, perturbations and local readouts. [Repeated crystallographic rebuilding](https://pmc.ncbi.nlm.nih.gov/articles/PMC2483474/) · [qFit multiconformer selection](https://pmc.ncbi.nlm.nih.gov/articles/PMC7737783/) · [Ground-state and bound-state controls](https://journals.iucr.org/d/issues/2017/03/00/ba5259/index.html) · [Small-molecule disorder refinement](https://journals.iucr.org/e/issues/2020/06/00/hb7907/index.html)

For residual density near heavy atoms, compare the sign and location of peaks around equivalent environments and the intensity or resolution dependence of reflection outliers. Request integration or scaling evidence when the fitted data alone cannot separate causes. For alternative proton assignments, compare parent-atom identity, valence, charge balance, nearby bond lengths, compatible symmetry contacts and the local H-omit map. Record whether each site was found in density, placed geometrically or remains hypothetical. A resolved host and an unidentified guest may legitimately have different confidence levels.
