---
name: small-molecule-crystal
description: 用本机 SHELX 和 PLATON 解析、精修小分子单晶，诊断 checkCIF 警告，交付最终 CIF、IUCr 官网 PDF 和中英文 Word 晶体学表。
---

# Cairystal

化学合理性和本次衍射证据优先，再处理 A/B 警告。比较候选时综合键连、占有率、热参数、差值密度和收敛情况。盲测只用获准的输入。[化学判断](references/chemical-first.md) · [English](SKILL.en.md)

## 开始

在技能目录运行 `python -B cairystal.py version --json`，记录版本和路径。新电脑先[安装并生成本机 profile](START.zh-CN.md)。新任务使用独立目录，保留原始 HKL 及其指纹；已有任务按原版本续跑。

## 一条主线

问卷生成配置后，运行 `python -B cairystal.py run autorun -- run --config JOB.json --output NEW_RUN`。

1. **读取样品。** 先从同一样品的 PCF、cif_od 等文件提取实验参数。剩余缺项集中问一次：① 颜色、形状、三维尺寸，例如“绿色，块状，0.050 × 0.051 × 0.052 mm”；② 所有可能元素（含溶剂和反离子），可附预期结构图片。未知项如实记录。元素清单只限定种类。[一次性问卷](references/one-time-intake.md)
2. **初解与指认。** 从 SHELXT 开始，核对初解中的元素、连接和占有率。若无可用模型，先排输入或环境故障，有合适搜索假设再试 SHELXD。有二维式时与本轮模型匹配，区分客户给出的结构和本次推断。[求解分流](references/mainline-and-exceptions.md) · [二维式与片段](references/known-structure-routing.md) 用户提供 SMILES 时，问卷中的文字可直接进入主线。任务配置也可指定 `smiles` 或 `smiles_file`。脚本用 RDKit 转换预期键连、电荷和氢数，并与新解的模型匹配。
3. **加氢与精修。** 按已核实的价态、质子化和局部几何加氢，使用 SHELXL 精修并检查权重、氢数、UNIT、热参数及末轮最大 |shift/esd|。在原始对照之外保存候选。[化学与加氢](references/chemistry-handoff.md) 确定空间群时核对系统消光。完整模型出现 SHELXL 强度警示且最强和最低角两组实测强度均偏弱时，在相同反射和权重下试一次经验消光校正（EXTI），保留对照。
4. **聚拢与本地验证。** 交付前完成 Assemble；如需移动独立位点，在工作副本重算 RES/CIF/FCF，核对占有率、PART 及原始反射，再读回最终 RES 和 CIF。聚拢状态与数值收敛分别核对。运行 PLATON；遇到结构相关 A/B，用 `route-problem` 找原因，`ab-auto` 执行支持的对照。模型变更后重新精修和验证。[分支与返回位置](references/flow-handoffs.md)
5. **官网与交付。** 固定最终含结构因子的 CIF，按本例授权提交 IUCr checkCIF，或按同一 CIF 指纹续取已有回执。核对官网 PDF 中的 A/B，用同一份冻结 CIF 生成中英文 Word，保存后直接交付。常规交付跳过 Word 排版检查和逐页审阅。将最终 CIF、官网 PDF、中文 Word、英文 Word 放入目标数据目录的 `Cairystal` 子目录，告知实际路径、剩余问题及缺件。[交付与恢复](references/delivery-completion.md) 冻结前，将同一样品 input.json、原始 HKL 与 experimental_metadata.json 配对，核对其中有来源的实验标量。限制输入的盲测可在任务配置中设 `use_sample_metadata: false`。 Word 正文只含编号表题和可编辑表格：晶体数据与精修、分数坐标与占有率、各向异性位移参数、键长、键角，以及 CIF 提供的氢键和对称操作。保留已列出的含氢几何和不确定度。单独重出表可运行 `python -B cairystal.py run report-tables -- --cif FINAL.cif --output NEW_FOLDER`。

## 主线遇到问题

读取本轮 `handoff.json` 或 `decision_packet.json`，继续助手负责的步骤。用 `python -B cairystal.py describe TOOL --json` 查工具接口。脚本覆盖不到时，可按当前密度和化学证据用原生 SHELX/PLATON 比较；已复核的候选从 `autorun continue-native` 接回当前任务。证据不足时保留部分模型，说明具体疑点。[工具索引与可运行命令](references/toolbox.md) · [原生续接](references/adaptive-science.md)

遇孪晶迹象先作有界对照；919/934 按固定清单试 OMIT，保留全数据对照。SQUEEZE 需本例授权并报告溶剂散射贡献。授权和已知事实复用，网络或文件生成故障从交付断点恢复。[A/B 处理](references/automatic-ab-mainline.md)
