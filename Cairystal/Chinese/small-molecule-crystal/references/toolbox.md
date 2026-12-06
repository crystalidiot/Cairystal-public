# 按问题选工具

在 Cairystal 技能目录运行命令。用实际路径替换大写占位符，路径含空格时加引号。工具清单及参数以 `assets/toolbox.json` 和原生命令的帮助为准。

## 从输入到运行

```text
python -B cairystal.py run doctor -- --profile PROFILE.json
python -B cairystal.py run intake-form -- --language zh-CN --output NEW_FORM
python -B cairystal.py run intake-accept -- --input ANSWERS.json --profile PROFILE.json --output NEW_INTAKE
python -B cairystal.py run autorun -- run --config NEW_INTAKE/autorun_config.json --output NEW_RUN
```

先将同一样品已有资料带入问卷。若已有 HKL/P4P 以外的原生输入，按[输入分流](mainline-and-exceptions.md)选 `inspect`、`setup` 或 `stage`。盲测时为 `project-metadata` 显式指定允许的 `--source`。[问卷与数据来源](one-time-intake.md)

## 按现象分流

| 遇到的情况 | 工具与依据 |
|---|---|
| SHELXT 无可用候选 | `solve-cascade` 检查是否满足 SHELXD 搜索条件；输入或环境故障先排错。[求解与试修](five-tool-enhancements.md) |
| 轻原子指认有疑问、图与模型不符 | `initial-review`、`chemistry-screen` 查本轮几何、热参数和密度；已知刚性片段缺失且有可信锚点时用 `fragment-place`。[轻原子筛选与强制对照](light-atom-screening.md) · [片段定位](fragment-placement.md) |
| 氢、溶剂或占有率难以分配 | `hydrogen-continue` 处理已核实的图，`water-h-trials` 比较水氢方向，`resi-solvents` 处理已辨认溶剂并保留局部标签。[氢](chemistry-handoff.md) · [溶剂 RESI](resi-solvents.md) |
| 长链、镜面或特殊位置无序 | `disorder-auto` 有界试修，`fragment-orbits` 核对对称像、共享位点与占有率。[无序主线](disorder-mainline.md) · [完整构型](complete-configurations.md) |
| 重复 A/B、异常反射或疑似孪晶 | `route-problem`、`repair-plan`、`ab-auto` 按原因比较修改前后；孪晶迹象先用 `twin-quick`。[警告与工具](problem-tool-library.md) · [OMIT 对照](automatic-ab-mainline.md) · [孪晶](quick-twin.md) |
| 模板难以表达笼、团簇、配位或客体 | `model-strategy`、原生 `stage`、`complete` 或 `autorun continue-native`。难建模的弥散溶剂可评估 SQUEEZE，保留授权、原模型和散射贡献记录。[原生建模](adaptive-science.md) · [SQUEEZE](squeeze-workflow.md) |
| 官网或 Word 中断、只需重新导出 | 用 `--expected-hkl` 和选定 CIF 指纹核对任务；按断点用 `resume-delivery`，同一回执只续取 PDF。已封存文件用 `export`。[续跑](case-resume.md) · [官网 PDF](official-pdf-transfer.md) · [复制交付](lean-delivery.md) · [顶层状态同步](delivery-state-sync.md) |

## 查命令与细则

```text
python -B cairystal.py workflow
python -B cairystal.py list --group validation
python -B cairystal.py describe complete --json
python -B cairystal.py run complete -- --help
```

`plan TOOL -- ...` 预览参数；`run TOOL -- ...` 执行并返回原程序退出码。具体执行记录以本次日志为准。`support` 将反馈留在本机。

[操作细则](operating-protocol.zh-CN.md) · [图与氢的合并精修、候选预算](streamlined-mainline.md) · [密度分级筛选](density-disorder-screening.md) · [无序与 PART](disorder-occupancy.md) · [对称构型](symmetry-configurations.md) · [工具方法来源](learning-method-map.md) · [材料方法](material-derived-tools.md) · [原生资源](native-performance.md) · [耗时诊断](speed-diagnostics.md) · [完整流程](workflow.md) · [交付续接](workflow-reliability.md) · [局部对照](evidence-repair-tools.md) · [工具接入主线](unified-mainline.md)
