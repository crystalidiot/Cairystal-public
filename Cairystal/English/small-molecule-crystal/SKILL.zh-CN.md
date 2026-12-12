---
name: small-molecule-crystal
description: 用本机 SHELX 和 PLATON 解析、精修小分子单晶，诊断 checkCIF 警告，交付最终 CIF、IUCr 官网 PDF 和中英文 Word 晶体学表。
---

# Cairystal

以化学合理性和本次衍射证据判断模型，再处理 A/B 警告。盲测遵守本轮输入范围。[English](SKILL.en.md)

## 从这里运行

新电脑先[安装软件并生成本机配置](START.zh-CN.md)。进入技能目录，记录版本和路径。问卷生成 JOB.json 后，从独立工作目录启动。已有任务按固定版本续跑。

```text
python -B cairystal.py version --json
python -B cairystal.py run autorun -- run --config JOB.json --output NEW_RUN --brief
```

| 阶段 | 该做什么 |
|---|---|
| 收数据 | 先读同一样品的 HKL、晶胞、波长及 PCF、cif_od 等实验记录。只问缺项，一次问清所有可能元素（包括溶剂和反离子，可附二维图或 SMILES），以及颜色、形状、尺寸，例如“绿色，块状，0.050 × 0.051 × 0.052 mm”。元素只限定种类。保留原始 HKL 和指纹。[问卷](references/one-time-intake.md) |
| 初解 | 六个晶胞参数和波长齐全时可从 HKLF 4 和 JSON 启动 SHELXT。用消光、对称性和密度检查候选；排除输入或软件故障后，有依据再试 SHELXD。[求解分流](references/mainline-and-exceptions.md) |
| 核对主体 | 有二维式就匹配本次原子与连接。重复主体先核对对应元素和键，再处理客体。多个 C/N 候选从同一起点短程比较；拟合都差时先找共同原因。结合化学和衍射证据选定模型。[二维式](references/known-structure-routing.md) · [候选比较](references/competing-models.md) |
| 加氢与精修 | 依据价态、质子化和局部几何加氢。测温未知时可用理想化 X–H 几何，CIF 保留未知。用 SHELXL 核对权重、占有率、氢数、UNIT、热参数、残余密度和收敛。[加氢](references/chemistry-handoff.md) |
| 聚拢与本地检查 | Assemble 后核对最终坐标及 RES/CIF/FCF 的配对，运行 PLATON。遇结构相关警告，用 `route-problem` 找原因，`ab-auto` 做有依据的对照；改过模型就回到精修和验证。[A/B 工具](references/automatic-ab-mainline.md) |
| 官网与交付 | 同样品实验参数核对后，固定含结构因子的 CIF。按本例授权提交 IUCr，已有同一 CIF 的回执则续取 PDF。核对官网 A/B，从同一 CIF 生成中英文 Word 表格。告知客户原始数据目录下 `Cairystal` 文件夹和四个文件的路径、缺件及遗留问题。[交付与恢复](references/delivery-completion.md) |

## 需要分支时

遇到 `review_hypotheses`，优先查看本次 [候选对照](references/hypothesis-trials.md) 的 `comparison.json`、原模型和聚拢模型。复核化学连接、分裂占有率、残余峰及孪晶重叠假设。只有经复核的模型可进入交付。

遇到 `review_graph_trials`，先读简报所指的 `assignment_review.json`。按初解标签对照不同候选中的指认和氢数。只有一个候选时先看最大位移对应的参数、热参数和差值密度，分裂提示须结合局部证据核实。

先读本轮简报的下一步和 `handoff.json`。用 `python -B cairystal.py describe TOOL --json` 查工具接口。无二维式或模板覆盖不到的化学可直接用本机工具对照，复核后从 `autorun continue-native` 接回当前任务。

- **无序或客体。** 先区分主体附近的局部残差与孔道内弥散密度。能指认的溶剂优先显式建模；SQUEEZE 对照须有本例同意，报告溶剂贡献。[密度分流](references/residual-route.md) · [特殊位置与整分子无序](references/orientation-guidance.zh-CN.md)
- **异常反射或疑似孪晶。** 先检查解释强度偏差的证据，再按固定清单比较 OMIT，保留全数据对照。仅改氢时可复用符合条件的同任务孪晶快查；超时保留为未判定。[工具索引](references/toolbox.md)
- **交付中断。** 从固定 CIF 或官网回执接着走。仅需重出晶体学表时用 `report-tables`。证据不足则交代哪些位点尚不能确定。[流程图与维护入口](references/flow-handoffs.md)
