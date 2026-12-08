# 从已有模型找客体的下一段

正常运行时，局部无序步骤检查两类情况。

1. 已加氢、带各向异性位移参数的一般位置碳链，跨晶胞反演中心形成独立的 4–10 个碳，且有异常键长和热椭球。比较两套各自中心对称的构象，以及一条完整链和其等权重反演取向。后者每个取向占 0.5。整条链也可从临时移去溶剂后重算的差值图独立追踪。
2. 已有可靠头部且有化学证据支持下一段为饱和碳链。程序从本次差值图和峰表找可相连的密度，同时比较不同方向和长度。已明确提供植醇乙酸酯时，可从酯头及近端烯键自动识别候选端点。其他已知连接可按下例提供当前端点，在一次比较内最多延伸三个碳。分支或双键前应终止本段。

```json
{"guest_chain":{"basis":"二维式显示 C7 外侧还有两步饱和 C–C，第二步为链端", "endpoints":["C7"], "next_saturated_carbons":2, "terminal_methyl_at_step":2}}
```

把字段加入任务配置或数据包原有 input.json。仅在已知末端为甲基时填写 terminal_methyl_at_step。也可从独立工作模型运行下列命令。成套目录需包含同名 case.ins、res、cif、lst、fcf、hkl。输出选一个新目录。

新增的一般位置有序碳在满占有、撤限后稳定且 UNIT 相符时，再试各向异性精修。坐标移动不超过 0.10 Å、位移张量正定、局部几何合理且本地 PLATON 未增加 A/B 类型或条数时，将通过的各向异性候选列在首选复核文件中。

```text
python cairystal.py run density-disorder -- guest-paths --baseline PAIRED_DIR --output NEW_DIR --profile PROFILE --input-json INPUT_JSON
```

保留对照、每次 SHELXL 精修和局部 PLATON 回执。查看 result.json 的 review_models、conditional_models、trials。撤掉本次新增的距离限制后，核对键长、键角、热参数、占有率、收敛和非键接触；相同位置合并显示。仅在放松限制时尚可的模型单列。失去键连、数据支持不足或局部精修失败时保留原模型。候选交付前仍要审核完整组分、化学式和结构因子。所报 A/B 为本地 PLATON。
