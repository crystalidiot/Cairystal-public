# 更新记录 / Changelog

日期为功能更新日期；标注“本地更新”的条目在所列发行版首次公开。 / Dates record the change; local updates were first published in the stated release.

## 2026-12-15 · 0.3.18-preview

没有二维结构式时，可根据连接和差值峰试加氢、核对元素及独立片段。新增 symmetry-screen 检查空间群与消光证据。对疑似无序的碳链，自动比较分裂范围和方向，保留单位置对照，列出待复核的键和氢。

When a molecular graph is unavailable, test H placement and review elements and fragments using connectivity and residual peaks. The new symmetry-screen tool checks systematic absences. For eligible carbon chains, compare split positions and extents against a single-site control and flag bonds and H sites for review.

## 2026-12-12 · 0.3.17-preview

当二维结构式对应多个独立分子时，先核对各分子的元素和连接。常规精修难以选定模型时，可自动比较加氢后的碳氮指认、局部环状端基无序，或对符合条件的三斜晶体试算轴互换孪晶。保留对照和诊断证据，供使用者复核。

Check element assignments and connectivity when a supplied molecular graph occurs more than once. If routine refinement leaves the model unresolved, compare hydrogenated C/N assignments, local terminal ring disorder or an axis-exchange twin hypothesis for eligible triclinic data. Keep the controls and evidence for review.

## 2026-12-08 · 0.3.16-preview

加强重复主体的元素与连接核对，先筛查全部 C/N 候选再分级续修；氢位置调整后可复用同任务中符合条件的孪晶快查，保留超时等未判定结果。同步局部碳链、客体及整分子取向比较，整理从收样到双语交付的主线，试算模型仅在明确选定后登记。

Review element roles and connectivity in repeated hosts, screen all C/N candidates before selective continuation, and reuse eligible same-job twin diagnostics after hydrogen-only edits while preserving inconclusive results. Include chain, guest and whole-molecule orientation comparisons; streamline intake through bilingual delivery and register exploratory models only after selection.

## 2026-12-07 · 0.3.15-preview

新增 report-tables 命令，可从最终 CIF 一次导出中英文两份纯表格 Word。常规交付复用同一生成器。同步晶胞测量参数和温度来源，改进已知二维连接的匹配及消光修正对照。

Export editable Chinese and English Word tables directly from the final CIF with report-tables. Routine delivery uses the same exporter. This release also improves cell-measurement metadata and temperature provenance, matching of supplied connectivity, and comparison of extinction refinements.

## 2026-12-07 · 0.3.15-preview；本地更新，首次公开于此版本 / local update first published here

将用户提供的 SMILES 接入新解的原子匹配，保留芳香连接。重复组分需核对完整连接关系。首轮精修前关联样品温度并保留标准不确定度。

Use supplied SMILES to match a fresh model, preserving aromatic connectivity. Require full adjacency for repeated components. Bind sample temperature and its reported uncertainty before the first refinement.

## 2026-12-07 · 0.3.15-preview；本地更新，首次公开于此版本 / local update first published here

两版 Word 共用最终 CIF。官网提交前读回晶胞测量反射数和角度范围，覆盖直接交付入口。

Use a shared final CIF for both Word documents. Read back the cell-measurement reflection count and theta limits before official submission, including direct delivery.

## 2026-12-07 · 0.3.15-preview；本地更新，首次公开于此版本 / local update first published here

官网提交前核对同一样品的实验字段。完整模型出现程序提示且强度分组支持时，试做消光修正对照。

Check same-specimen experimental fields before submission. Compare an extinction refinement for a complete model when the native warning and intensity bins support it.

## 2026-12-06 · 0.3.14-preview；仓库文档修正，发行包不变 / repository documentation only; archives unchanged

补齐 0.3.13 → 0.3.14 的累计变化和验证范围，涵盖 SHELXL 输入、等价氢、保存聚拢坐标、PLATON 故障返回、交付文件配对、操作主线与 SADABS 元数据。[逐项说明](docs/releases/0.3.14-preview.md)

Document the cumulative changes from 0.3.13 to 0.3.14 in SHELXL input, equivalent H atoms, saved assembly, PLATON failures, delivery, workflow and SADABS metadata, with the verification scope. [Detailed changes](docs/releases/0.3.14-preview.md)

## 2026-12-06 · 0.3.14-preview

新任务统一使用标准解析流程。移除快速模式命令、快速工具和临时模型放宽收敛的分支，旧任务可用固定旧版本继续。同步已验证的聚拢保存与重读、SHELXL 输入和 CIF 配对检查，以及 SADABS 吸收参数句末标点修复。

Use the standard workflow for new jobs. Remove the fast command, its toolbox entry and relaxed provisional convergence rules. Existing jobs can continue with their pinned release. Include validated assembly and reopen checks, SHELXL input and CIF pairing fixes, and punctuation handling for SADABS absorption metadata.

## 2026-12-05 · 0.3.13-preview

常见溶剂 RESI 模板由 12 种扩充至 38 种。新增 26 种醇、酯、酮、醚、烃、卤代烃及含氮溶剂；清单支持中文名称、分子式和分残基调用。重原子连接图相同时保留可能的溶剂，按样品给定候选及键长检查进入无序试算。工作 INS 缺少 ACTA 或 LIST 4 时，在续修副本中补齐 CIF 和结构因子输出。

Expand the solvent RESI catalogue from 12 to 38 entries, adding 26 neutral solvents with Chinese names, formulas and aliases. Keep candidates that share a heavy-atom graph; check supplied identities and bond lengths before disorder trials. Supply missing ACTA/LIST 4 output requests on the working copy for CIF and structure-factor pairing.

## 2026-12-05 · 0.3.12-preview

增加 12 种常见溶剂的原生 SHELXL RESI 模板，支持按本次实测位置输出片段或完整工作 INS。对含编号 RESI 的模型分组加氢、续修、核对占有率和各向异性参数，保留组内标签和限制引用；同名原子在中英文报表中按编号区分。用重复 THF 和反演相关半占有二氯甲烷完成实际续修、官网结构因子验证和双语交付。

Add twelve callable SHELXL solvent residues, with specimen-bound placement into a fragment or working INS. Continue numbered residues through hydrogen placement, refinement and CIF/RES pairing with qualified atom names, occupancy and ADP checks. Validate repeated THF and an inversion-related half-occupied dichloromethane against measured reflections, official structure-factor PDFs and bilingual reports.

## 2026-12-05 · 0.3.11-preview

在普通二维结构的多个 C/N/O 指认间先做短程精修。首个试算需要续算时，其余指认沿用完整轮数。保留单一候选失败的记录，继续测试其他候选；收敛、连接关系、热参数和拟合质量分别检查。官网验证期间从冻结的 CIF 预生成双语表格，收到官网 PDF 后填入实际警告。增加五类真实样本的成对回归对照。

Screen competing ordinary C/N/O graph assignments with short refinement; use full cycles for later assignments when the first probe needs continuation. Keep failed comparisons unresolved while evaluating their siblings. Check convergence, connectivity, displacement parameters and fit separately. Prepare bilingual tables from the frozen CIF during official validation, then bind the actual PDF alerts. Add paired regression checkpoints for five real crystal examples.

## 2026-12-05 · 0.3.10-preview；仓库文档修正，发行包不变 / repository documentation only; archives unchanged

修正仓库中英文首页日期，将官网 checkCIF 仅下载 PDF 的最新说明置顶，移除重复及错误版本标记的首页旧摘要；发布脚本同步核对首页版本、日期和最新说明。本次仅更新仓库文档与发布检查，技能代码、下载包及旧 Release 均不变。

Correct both repository homepage dates, put PDF-only official checkCIF retrieval first, and remove duplicated or incorrectly versioned homepage summaries. Release tooling now generates and verifies homepage version, date and latest notes. Repository documentation and release checks only; skill code, archives and existing releases are unchanged.

## 2026-12-05 · 0.3.10-preview

官网默认只下载 checkCIF PDF，不再等待 ckf.html；含结构因子验证、PDF 结构因子确认与 A/B 解析、中英文 Word 均保留。增加无损压缩响应、分段计时及完整/部分回执复用，POST 结果不明时不重复上传。两份既有 CIF 未改动、未重新求解精修，各提交一次后新旧下载流程共用回执；V26 下载 47.86→4.39 秒，P71 272.76→10.68 秒。此为官网回执后的下载阶段，不是结构解析总耗时。

Official delivery downloads only the checkCIF PDF by default, without waiting for ckf.html. Structure-factor validation, PDF confirmation and A/B parsing, and bilingual Word remain. Add lossless response compression, transport phase timing and complete/partial receipt reuse, without retrying an uncertain POST. Two unchanged existing CIFs were each submitted once, with both download versions sharing the same receipt; retrieval was 47.86→4.39 s for V26 and 272.76→10.68 s for P71. These are report-retrieval times, not complete structure-solution times.

## 2026-12-04 · 0.3.9-preview

合并唯一图匹配的元素/标签/加氢准备；将必要改名并入权重精修，模型稳定时有据停止追权重；异常候选去重并保留未运行方案；旋转网页改为选配。化学判断、官网含结构因子验证及中英文 Word 保留。两套输入各做新旧从头求解；高氯酸盐官网外耗时约 37.94→36.20 秒，但官网等待增加使总耗时 120.56→148.63 秒，不能声称普遍全流程提速。第二组有边界接触和收敛介入，保留 C 警告及限制。

Combine element, label and H preparation for a unique complete graph; merge necessary naming with weighting, stop only on documented model stability, deduplicate bounded exception trials while retaining deferred plans, and make the interactive viewer optional. Chemistry checks, official structure-factor validation and bilingual Word remain. Two inputs were independently solved with both versions. Perchlorate time outside official validation decreased from 37.94 to 36.20 s, but official waiting raised total time from 120.56 to 148.63 s; no general end-to-end speedup is claimed. The second input required boundary-contact and convergence intervention; remaining C alerts and limitations are retained.

## 2026-12-04 · 0.3.8-preview

已完成产物用 export 直接整理：一次源文件指纹核对、复制后核对，支持多个目标和同目标重复调用。无需重解、重传、重建报表或反复逐页检查。AB 单列为科学问题，正常交付诊断文件；内容/对应关系/版面错误仍需处理。两套既有真实交付的整理实测约 0.90–0.94 秒降到 0.38–0.39 秒；仅为文件整理耗时，不是结构解析全流程加速。

Export completed sealed artifacts directly with one source-hash pass and verified copies; independent destination receipts support repeat exports. No repeated solve, upload, report generation or unchanged-page review. Preserve AB as scientific findings while delivering diagnostic files; integrity/content/layout errors still require correction. Two existing real deliveries took about 0.90–0.94 s before and 0.38–0.39 s after for export only, not total refinement.

## 2026-12-03 · 0.3.7-preview

将有依据的长链重建、同晶胞高对称筛查与镜面叔丁基候选接入主线；传递二维图映射，精修后核对特殊位置占有率。修复原始 HKL 前导空行、氢重建时序和碳标签问题。三例复测：镜面例改善，长链与团簇仍保留未解决问题。

Connect bounded reviewed-chain reconstruction, same-cell symmetry tests and mirror tBu candidates to the mainline; carry current 2D mappings and audit special-site occupancy. Fix leading HKL blanks, H reconstruction order and carbon labels. Three reused-case retests: mirror model improved; chain and cluster remain partial.

## 2026-12-03 · 0.3.6-preview

二维结构辅助路线明确用于普通小分子、盐、配合物、团簇和 MOF；原子齐全先匹配元素，缺少刚性片段再定位试修。补齐按日期的更新日志，并核对各下载包版本一致。

General 2D-assisted routing: graph/element comparison for complete scoped models, anchored placement for missing rigid fragments across molecular and extended structures. Add dated release history and consistent package versions.

## 2026-12-02 · 0.3.6-preview；本地更新，首次公开于此版本 / local update first published here

新增 fragment-place：用独立理想片段、当前锚点和差值峰生成候选，检查周期碰撞并进行 SHELXL 对照；修正多行 RES 标题和等价对称平移处理。

Add fragment-place: independent ideal geometry, current anchors/Q peaks, periodic clash checks and SHELXL trials; handle multiline RES headers and lattice-equivalent symmetry translations.

## 2026-11-27 · 0.3.6-preview；本地更新，首次公开于此版本 / local update first published here

轻原子比较前检查本次密度、热参数和局部几何，跳过低优先级 C/N/O 单点试修；保留强制比较、完整比较和证据不足时的回退。

Triage C/N/O single-site comparisons using current density, displacement parameters and geometry, retaining forced/exhaustive comparisons and evidence-insufficient fallback.

## 2026-11-26 · 0.3.5-preview

修复文件已交付但顶层任务仍未完成的状态同步；恢复时核对最终 CIF、官网 PDF、中英文 Word 和原始 HKL，避免重复求解或上传。

Synchronize completed delivery with the parent job; verify final CIF, official PDF, bilingual Word and original HKL before reusing outputs without re-solving or re-uploading.

## 2026-11-26 · 0.3.4-preview

统一入口、版本信息和主线/工具路线；合并重复 SOP，默认标准模式，保留显式快速模式。

Unify entry point, release identity and mainline/tool map; consolidate SOP instructions, with standard mode by default and explicit fast mode.

## 2026-11-25 · 0.3.3-preview

集中比较本轮元素候选；按复核化学图续接加氢；完善报告交付衔接、快速模式预算和有界孪晶对照。

Batch current-run element contrasts, continue hydrogen generation from reviewed chemistry, improve delivery handoffs, fast-mode budgets and bounded twin trials.

## 2026-11-23 · 0.3.2-preview

公开中英文技能与安装交接包；明确化学合理性优先，支持核验后的同任务报表复用，并保留结构警告诊断。

Publish Chinese/English skills and installation/handoff packages; prioritize chemistry, allow verified same-job report reuse and retain structural-alert diagnosis.
