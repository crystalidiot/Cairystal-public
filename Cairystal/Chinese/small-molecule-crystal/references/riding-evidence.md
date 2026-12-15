# 没有二维式时怎样读候选 / Reviewing trials without a supplied graph

## 中文

当两个取代芳环的连接相符，末端 N 价态未闭合、近核有正差值峰，且另一环已有峰支持的羟基时，可对唯一疑点试算 NH₂、O 和 OH。只有 O 模型的新差值峰指向明确的受体，才建立 OH。比较同权精修、残余密度和片段键价，并在聚拢后复核。若 `comparison.json` 中存在 `donor_control`，按原标签及各自的重命名表找位点。保留元素和质子化复核。反演相关的平面三连接芳碳记入 `inversion_bridges`，避免误报漏氢，仍需核实跨对称连接。

五个非氢位点的小模型只有在[空间群对照](symmetry-trials.md)给出工作优先项时才进入本地试算。若末端氮邻接羰基碳，且出现两个方向、距离和共面性均相符的独立峰位，可另试 HFIX 93 的 NH₂ 候选。保留原方案，精修后重新核对两个氢的位置与总数。

本地自动分流以 `pipeline/first_model_trial/decision.json` 为据。先看 `issues`，遇到多个候选先查对称性，重复主体先于客体。脚本会对有方向性差值峰的醛基 CH、C–CH₂–N 做一次补氢试算，聚拢后以母原子的对称操作转换峰向量。若简单键价无法闭合，只有一个满足几何、相对 U 和键价条件的六元环取代位点时，可另试 N→C。该方案始终保留元素复核。遇到 919/934 时读取同一模型的 FCF，记录加权偏差，不删除反射。

脚本按最终坐标重建简单连通图，核对氢归属、常见价态、电荷及一套可行的单双键组合。只覆盖有限的有机物和简单季铵卤盐。检查结果不唯一，也不能证明元素正确。仅在明确要求本地计算且没有阻断项时输出 `working_model_ready`。测量信息缺失照实列出。仅一条消光违例且没有等价重复记录、强度在 5 至 8 倍标准差之间、低于至少 100 条正强度非消光记录中位数的十分之一时，允许准备本地草稿并保留警告。此条件只控制草稿生成，不能排除低对称性。提交前仍须复核。所有目录均保留原始对照。

`autorun` 只为列出碳和氢、没有可信二维式的首次求解尝试此分支。输入须为与原始文件哈希一致的普通 HKLF 4，模型尚未加氢。只在一个初解通过数值筛查时试算。筛查要求 6–80 个独立非氢位点，均各向异性，无 NPD，R1 < 0.09，最大位移与标准不确定度之比不超过 0.20。这些数值只用于控制试算规模。多个初解仍要核对消光、强度统计、空间群和化学证据。没有观察到消光违例也不能证明空间群。

打开 `pipeline/first_model_trial/comparison.json`。先看 `retained_stages`、`absence_screen`，再看 `trials` 里的原始标签、`plan.rename`、`element_changes`、各次精修指标和 `held` 原因。消光违例按未合并原始记录计数。同一反射可能出现多次。不同空间群的 R 值不能直接作为排名依据。

- `carbon` 根据近邻、键长和几何提出常见碳氢。跳过与金属接触的母原子、特殊位置及跨边界的成键环境。部分占有、PART、RESI 或特殊反射处理转专门流程。
- `donors` 只试算有唯一方向性正差值峰的部分 NH/OH。核对峰是否更像错指元素、未解析的无序或成键密度。少量偏离角平分线的 NH 还需峰指向邻近氧，才按峰方向用 0.88 Å 的理想化距离试算 AFIX 3。距离是模型假设。
- 金属桥中若短 O–C–N 和多组 O–C–O 相似，可对照换氧。六元环中若同时出现两条短键及偏低的相对 U，可试算去氢换氮，再从新差值图检查是否要试加 N–H。仅支持一至两个可疑位点的联合对照，不穷举所有互变异构或质子化组合。
- 若两个加氢候选仅因位移略大未通过，允许在权重预算内用同一建议权重再比较一次。跨权重的 wR2 不直接比较。初始精修不足、权重异常或试算失败时保留诊断。

先看 `open_sites`。如果有未解决的碳位点或选定的结构警告，按部分模型处理。部分烯基 CH 和卤代亚甲基 CH₂ 还要核对方向和数目均匹配的差值峰。`partial=false` 只代表这些筛查项没有触发，不能证明氢数、价态或电荷正确。

查看 `before/paired` 和 `after/paired` 中配对的原生文件及各自的本地 PLATON 结果。核对价态、电荷、溶剂、氢键、残余密度及待定元素。对配位体系尤其注意跨晶胞连接及重原子的特殊位置。`review_riding_trial` 仍是待复核状态。只有经审查的模型可从 `continue-native` 继续。此分支不删反射、不做溶剂掩膜、不自动采纳或上传。

## English

For one under-coordinated terminal N with near-site positive residuals and a matching hydroxyl-substituted aromatic ring, compare NH₂, O and OH. Require a fresh directional peak on the O trial and a single plausible acceptor before testing OH. Check the same-weight fits, residuals and neutral fragment valence including after assembly. Use `donor_control` and per-trial label maps in `comparison.json`. Element and protonation review remains open. Planar three-connected aromatic carbon bonded to its inversion mate appears in `inversion_bridges` for connectivity review rather than as a missing H.

Five-site H-free models require a provisional source from the [setting comparison](symmetry-trials.md). A terminal nitrogen on a carbonyl carbon can receive a separate HFIX 93 trial only with two distinct coplanar peaks at plausible angles and distances. Recheck both H positions after refinement and assembly.

Read `issues` in `pipeline/first_model_trial/decision.json` before opening full logs. Compare competing settings first and repeated hosts before guests. Directed peaks can trigger one additional formyl CH or C–CH₂–N trial. Transform peak vectors with the parent during assembly. A unique substituted six-ring N site with geometry, relative U and valence evidence can trigger an N-to-C comparison. Retain it for review. For 919/934 inspect the paired FCF without omitting observations.

Connectivity, H parents, common valences, charge and one possible single/double bond assignment are screened on the saved coordinates. This covers simple organics and limited quaternary ammonium halides. It does not identify a unique molecule. Only explicitly local jobs with no blocking issue reach `working_model_ready`. Retain missing experimental fields and warnings. A single unrepeated forbidden row between 5 and 8 sigma and below a tenth of the median of at least 100 positive allowed observations can permit draft preparation with a warning. This heuristic cannot exclude lower symmetry. Review before delivery.

Review `open_sites` first. Unresolved carbon parents and selected site alerts flag a partial model. Vinyl and halomethylene extensions need matching peak directions and counts. A clear screen alone does not establish correct valence, charge or hydrogen counts.

On a fresh H-free HKLF 4 model with C and H listed and no supplied graph, autorun can generate a provisional comparison. Only one starting point may pass the numerical screen (6–80 fully anisotropic heavy sites, no NPD, R1 below 0.09, max shift/s.u. at most 0.20). This does not establish symmetry. Review all retained settings and the raw rows violating systematic absences. Repeated measurements are possible. Missing rows cannot prove an extinction.

Read `pipeline/first_model_trial/comparison.json`. Follow original labels through the rename and element maps. Carbon H proposals use local geometry. Metal-bound, special or cross-boundary parents are skipped. Partial populations, PART and RESI require other procedures. N/O donors require an unambiguous directed positive peak. An off-bisector N–H trial also requires a nearby oxygen along the peak direction and uses an idealized 0.88 Å AFIX 3 vector.

Compare repeated O–C–O bridges with a similar O–C–N end. For one or two short-bond, low-U six-ring C sites, trial N with the attached H removed and inspect fresh peaks for N–H. The joint test is not an exhaustive protonation search. Near-converged H variants may be retried once with a common suggested weight within budget. Do not compare wR2 across different weights.

Review the paired native files in `before/paired` and `after/paired`, local PLATON alerts, valence, charge, disorder, connectivity and H-bond evidence. Keep unresolved or rejected hypotheses visible. Only a reviewed model may proceed through `continue-native`. This branch never adopts a solution, omits observations, masks solvent or uploads data.
