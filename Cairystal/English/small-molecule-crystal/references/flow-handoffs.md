# 主线与工具衔接 / Workflow and tool handoffs

主线唯一数据源为 `assets/console/workflow-data.json`；命令行 `workflow --json` 与工作台读取同一份。工具接口唯一目录为 `assets/toolbox.json`，版本只读 `release_info.json`。本页说明共同衔接规则，避免在多处复制操作策略。

```mermaid
flowchart TD
  A[输入与实验信息 Intake] --> B[SHELXT 初解 Solve]
  B --> C[元素与氢 Chemistry]
  C --> D[SHELXL 精修 Refine]
  D --> E[本地验证 Validate]
  E -->|选定模型| F[IUCr checkCIF]
  F --> G[中英文 Word / Cairystal 交付]
  B -->|初解失败且有搜索依据| T[SHELXD 对照]
  T --> C
  E -->|结构异常| R[按原因选择工具和对照]
  R --> D
  F -->|403 或下载故障| H[同一 CIF 浏览器提交或回执恢复]
  H --> F
```

| 结果 / Result | 下一步 / Continuation |
|---|---|
| 化学、占有率、氢或无序仍有歧义 | 助手读取本次候选、密度和诊断，继续有依据的比较；保留明确的未解决处。 |
| 固定清单 OMIT 通过实现的接受检查 | 选定新 CIF/FCF，重新精修验证后回主线；保留 all-data 对照。 |
| ready_for_official_delivery 且上传已授权 | resume-delivery 使用原选定模型，不重解、不切换 CIF。 |
| 官网已有回执 | 核对 CIF 指纹后续取 PDF；提交结果未知时不自动重复上传。 |
| 官网 PDF 已与 CIF 配对，双语 Word 已生成 | 自动 finalize/交付到原客户数据目录；缺失或 finding 不能伪装完成。 |

`describe TOOL --json` 保持各原生工具的输入/输出/退出码约定，并列出主线位置。此路线图不调度额外计算，也不把建议当作已实现的自动科学选择。实际自动化由 autorun、ab-auto 和交付续接脚本负责。

```text
python -B cairystal.py run resume-delivery -- --run FINISH_DIRECTORY --data-dir ORIGINAL_DATA_DIRECTORY --authorize-iucr-upload
```

授权仅在当前样品范围内传入。任务记录的 HKL/CIF 指纹和原始客户目录随交接保留；旧封存点缺原始目录时明确提供 --data-dir，不猜中间模型目录。

English: CLI and console share one route map. Native tool output/exit contracts stay unchanged. Scientific ambiguity goes to current-case evidence review; model edits return to refinement. Network/report failures resume the selected model. Generated files and automated QA do not certify chemical correctness or replace outstanding findings.

## 改哪一处 / Where to make a change

| 想调整的行为 | 实际入口 | 看什么记录 |
|---|---|---|
| 哪一步自动继续、在哪里暂停 | [crystal_autorun.drive](../scripts/crystal_autorun.py) 调度 solve → match → finish → 必要时 deliver。每步交回刚核验的 pipeline 状态。 | autorun.json、handoff.json |
| 准备数据、初解、本轮候选 | [crystal_pipeline](../scripts/crystal_pipeline.py) 驱动 [crystal_session](../scripts/crystal_session.py) 和原生程序。 | session/stages、initial_review.json |
| 重复主体、C/N 比较与加氢 | [repeated_host](../scripts/repeated_host.py) 核对对应元素及连接。[staged_graph_trials](../scripts/staged_graph_trials.py) 调度短试验与续精修。[graph_assignment](../scripts/graph_assignment.py) 根据证据选择并登记模型。 | short_screen.json、各候选的 attempts.json、图匹配 result.json |
| 权重、聚拢、PLATON 与 A/B | [routine_finish](../scripts/routine_finish.py) 负责精修收尾与本地验证，异常交 [ab_auto](../scripts/ab_auto.py) 比较。 | state.json、local_validation、automatic_AB |
| 官网、Word 和客户文件 | [deliver_ready](../scripts/deliver_ready.py) 将选定模型交给 [crystal_delivery](../scripts/crystal_delivery.py)。可用既有回执续取 PDF。 | delivery_run/result.json、customer_delivery.json |

常规变更放在负责该步骤的模块。专业分支在工具说明中维护，通过工具索引或这里链接。涉及化学判断时保留原始数据、对照模型和选择依据。修改交付路径时同时核对首次交付、续交、已有回执及授权缺失的情形。

**主体分歧。** 若下一步为 `review_repeated_host`，在 `first_models[].repeated_host` 查看对应位置，结合化学式、键长、价态和差值密度判断。若差异有化学依据，在该阶段的 `host_review.json` 记录当前 `cif_sha256`、`res_sha256` 和 `repeated_host_basis` 后再处理客体。

**二维式候选待定。** `review_graph_trials` 指向本轮 `assignment_review.json`。用初解标签定位同一位点在不同候选中的新编号、元素、拟加氢数、Ueq 和近邻。近邻表的 1.95 Å 范围仅供定位。唯一候选仅余收敛问题且同一参数连续同向衰减时，允许沿用原模型、权重和反射续修，最多两次，每次 20 轮。衰减过慢、振荡或出现其他异常时转入复核。若二维图已经展开到两个化学式单元，收尾按经指纹核对的 `effective_graph.json` 和对应原子映射检查两份主体。

**Unresolved graph trials.** Follow `review_graph_trials` to compare original sites across renaming. The listed contacts within 1.95 Å are geometric neighbours. A single hypothesis with only a consistently decaying shift may receive up to two unchanged 20-cycle continuations. Stalling, oscillation and other findings require review. For an expanded two-unit hypothesis, the final review uses the verified `effective_graph.json` and matching atom map.

**分支入口。** [局部差值图](atom-diagnostics-and-trials.md#difference-maps-and-native-failures) 支持一次查询多个位点；[客体链与反演中心](guest-paths.md)、[整分子取向](whole-orientations.zh-CN.md)、[特殊位置、金属簇与孪晶](complex-structures.zh-CN.md) 各有对应的对照方法。长链无序用 `density-disorder -- chain-scope`。系统消光与经验消光校正 EXTI 分别在选空间群和模型精修阶段检查。

For conflicting repeated-host roles, inspect the mapped sites in `first_models[].repeated_host`. Record any chemically supported difference under `repeated_host_basis` in a `host_review.json` bound to the current CIF and RES hashes. For domain-specific comparisons see [guest paths](guest-paths.md), [whole-molecule orientations](whole-orientations.en.md) and [complex structures](complex-structures.en.md). Each short trial keeps its native artifacts and metrics. Publishing a selected candidate also synchronizes experimental metadata for the mainline.
