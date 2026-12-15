# 空间群与消光对照 / Comparing space groups

## 中文

### 含氢模型的二次选择

若本地检查只剩禁戒区缺测或少量弱违例，脚本可对常规第 14 号空间群再做一次同组成对照。要求无氢模型中只剩一个稳定的初解，其余均有非正定热参数。对没有禁戒区记录的情形比较三个同晶胞子群。有违例时只试对应方向，限最多两组、每组仅一行超过 5σ 且低于 8σ，强度低于允许反射正强度中位数的 5%，超限行不超过禁戒区观测的 0.5%。这些是安排本地计算的经验界限。

同一 HKL、整胞组成、非旋转骑乘氢和 WGHT 下复算。交集至少 100 个有符号指标、覆盖至少 85% 观测行。较低对称性候选明显改善共同反射拟合、稳定而坐标分离，或能解释异常反射时，继续复核。检查 `pipeline/first_model_trial/decision.json` 的 `matched_settings` 和 `pending_review`。此处的含氢比较与先前无氢初筛分开保存。未知和违例必须原样报告。本地工作稿不确认空间群，不能据此提交官网。

常规解结构用 autorun。只有 HKL 或希望独立检查某个指标设置时，使用下面的命令。在同一个原始坐标轴设置下列出候选。可选的 --profile 仅使用可信本机环境文件。

    python -B cairystal.py run symmetry-screen -- --hkl data.hkl --group "P 21/c" --group "P 21" --profile PROFILE.json --output NEW.json

结果中 measured_rows 是实际记录的禁戒反射行数。rows_gt5 统计 I/σ(I) 大于 5 的行，families_gt5 按该候选空间群的对称操作归组。repeated_gt3 表示其中有至少两次记录超过 3σ 的组数，记录未必独立。未测、被仪器软件过滤或预先合并的区域不能从 HKL 恢复。not_observed 不提供消光支持。没有系统消光条件的设置也可能没有禁戒行。

自动流程保留每个初解的无氢 SHELXL 对照。存在多个初解时复用已完成的同批精修。无二维式且只有一个常规 b 轴唯一的 P 21/c、P 21/n 或 P 21/a 候选时，若本次加氢试算前的消光筛查发现多行超过 5σ 或单行达到 8σ，最多增加一项同晶胞的指数 2 子群对照。仅 h0l 异常时保留二一螺旋轴，仅 0k0 异常时保留滑移面，两区均异常时尝试保留反演。记录原点平移，验证空间群操作和晶胞原子数。新拷贝施加确定的 0.015 Å 微扰，10 轮各向异性精修。只有位移尚未稳定且不超过 1 时可按原权重再做 10 轮。部分占有、特殊位置、孪晶和掩膜等超出此展开范围。子群控制基于本轮初解，不能穷尽其他结构解。

查看 pipeline/symmetry_trials/comparison.json。先看 status 与 working_source，再查 models、common 及 predictions。比较原始 HKL 哈希、收敛、非正定热参数、差值峰、结构中实际元素数、短接触及配位。不能直接跨空间群按 R₁ 排名。共同指标偏差用各候选 LIST 4 的计算强度，分别对同一组有符号的实测指标拟合正比例因子。重复行总权重为一。只做描述性比较，不额外合并 Friedel 对，不改写 HKL。对挑战原设置的每组最强正违例，另列备选模型的预测及按原始实验不确定度估计的偏差。这是使用同一批数据的诊断，不能视为独立验证、正式显著性检验或剔除清单。

- working_preference 只允许继续局部建模。missing_absence_coverage 可试算，但保留对称性复核。仅有一套通过稳定性检查的常规模型时才允许把下限从六个非氢位点扩展至五个做试算。
- conflicting_absences 表示数值上稳定的模型仍与观测冲突。检查原始帧、积分、可能的多晶域和索引设置。competing_stable 表示多套模型均可收敛。核对化学连接和残余峰，不由程序选择最终空间群。
- 继续工作前先查简报，已跑的对照无需重复。新计算不更改原模型或原始反射，不产生上传授权，不触发自动删点。

### 元素复核和聚拢后仍有强消光违例

对符合范围的常规第 14 号空间群，组分连接与键价检查通过且强违例不超过 100 组时，另取一个子群试算。保留整胞组成、原始 HKLF 4 和骑乘氢相对位置（含 AFIX 137、147）。先做 10 轮；若仅位移未稳、最大位移与标准不确定度之比大于 0.01 且不超过 0.5、无非正定热参数，再做一次 30 轮。每次输入 WGHT 必须与母模型相同，RES 写回时每项允许 0.000001 的舍入差。此对照不自动改空间群、删反射或提交官网。

简报看 `absence_check`，原始行看 `pipeline/first_model_trial/matched_settings/reflections.csv`。组内至少一行 I/σ(I) > 5，弱值和负值也保留。HKL_line 是从 1 开始的文件行号，不是帧号。still_gt5 只统计强观测中按共同指标定标后绝对偏差仍超过 5σ 的行。若对照稳定且全部仍超限，先核对原始帧、积分与索引；仅部分超限则比较两种设置。对照不稳、预测缺失或执行出错时先查该问题，不能用其判断空间群，也不能认定原始数据有误。

## English

### Selection after riding-H refinement

If the only issue is missing absence coverage or a few weak violations, one stable group 14 parent may be compared to same-cell subgroups after the other H-free models show non-positive-definite ADPs. Test three subgroups for missing coverage or the affected direction for weak conflicts. The latter must involve at most two families, one row per family between 5 and 8 sigma, below 5% of the median positive allowed intensity, with at most 0.5% of measured forbidden rows above 5 sigma.

Use the same HKL, cell contents, non-rotating riding groups and WGHT. Require at least 100 signed indices covering at least 85% of measured rows. A meaningful common-fit gain, stable displaced sites or an alternative accounting for the flagged intensities requires review. Read `matched_settings` and `pending_review` in `pipeline/first_model_trial/decision.json`. These empirical screens permit local drafts only. Disclose missing data and conflicts. No automatic symmetry confirmation or submission.

Use autorun for normal modelling. The independent command above reads measured HKLF 4 rows for named settings on the original axes. Supply a trusted local profile when needed. Counts distinguish observations, symmetry families and families with repeat signals. Rows may be correlated. Empty coverage does not establish an extinction. The tool cannot recover filtered reflections.

The coordinator reuses native H-free baseline refinements. For one graph-free b-unique primitive group 14 setting, multiple rows above 5 sigma or one at 8 sigma can trigger one same-cell index-two subgroup trial. A glide conflict retains the screw, a screw conflict retains the glide and conflicts in both zones prompt an inversion-only trial. A verified origin shift and coset expansion conserve full cell contents. The second copy has a deterministic 0.015 Å perturbation. Allow ten anisotropic cycles and one ten-cycle same-weight extension for a remaining shift up to one s.u. Special sites, partial populations, twins and masks are outside this expansion. An unsuccessful control cannot exclude a space group.

In pipeline/symmetry_trials/comparison.json check status and working_source, then models, common and predictions. Compare convergence, ADPs, composition, geometry and residuals. The descriptive common-index statistic fits one intensity scale per LIST 4 model, using the original signed indices with unit total weight per repeated index. No extra Friedel merging. Predictions use each flagged family's largest positive standardized observation and the original sigma. These in-sample estimates do not establish significance or justify removal.

A working preference permits further local work. A sole stable starting model may be tested from five non-H sites. Missing coverage, conflicting absences or competing stable models still require review. No final space group, reflection rejection or external submission is authorized here.

### After reassignment and assembly

Require exact parent WGHT inputs on both runs. Allow up to 0.000001 per component for the printed RES echo only.

For unresolved conflicts in selected b-unique group 14 models with closed component checks, use one diagnostic on the refined parent. A maximum of 100 flagged families bounds this extra pass. Preserve full-cell contents, HKLF 4, weights and the explicit riding H vectors (including AFIX 137 and 147). Use ten cycles and at most one 30-cycle continuation for shift alone above 0.01 and at most 0.5, with zero NPD. Compare only the tested subgroup. An unstable control cannot rank settings.

Read `absence_check` in the brief and `matched_settings` in the decision record. The raw-line CSV in `pipeline/first_model_trial/matched_settings/reflections.csv` includes every observation of the flagged families, sorted by decreasing I/sigma. A family has at least one row above 5 sigma. The repeated count requires two or more rows above 3 sigma in the same parent orbit. These rows can be correlated. HKL_line starts at one, including empty lines, and does not identify a detector frame. Missing predictions stay blank. For measured rows above 5 sigma, still_gt5 counts absolute deviations exceeding five input sigmas after common-index scaling. Treat calculations from unstable controls as exploratory only. The prediction list in JSON uses just the peak per family.

If every strong discrepancy persists with a stable comparison, check original images, integration and indexing if available. If only some persist, review both settings. Check missing coverage or execution failures separately. No automatic assignment, removal, upload or formal acceptance. A differing intensity need not be an experimental error.
