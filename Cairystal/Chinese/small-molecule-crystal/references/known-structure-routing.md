# 二维结构辅助路线 / Known-structure routing

此路线通用于普通小分子、盐、配合物、团簇和 MOF，不按材料名称决定能否用实空间片段定位。优先依据片段刚性、可信锚点和本次密度，不能假定 MOF 必然比小分子更适合。

1. 二维式先转成可靠连接关系；核对元素、电荷、反离子和溶剂。图片识别不确定时由助手复核，不将 Cl/Cu、漏水等识别错误当成化学事实。
2. 明确图的范围：整不对称单元，或仅当前模型中指定标签所对应的片段。一张分子图不能自动决定 Z、Z′、溶剂含量或整晶胞组成。
3. 原子基本齐全：先做连接匹配和元素比较，必要时本轮 C/N/O 对照。避免无谓的片段搜索。计数相同不证明结构已完整。
4. 缺少已知刚性片段：独立构造合理三维几何，选择本次模型的可信锚点，使用 `fragment-place`。两个锚点搜索绕轴取向，三个以上非共线锚点配准；本次密度支持后作 SHELXL 试修。苯环、刚性杂环、四面体离子等均可考虑。
5. 柔性链、锚点不足、特殊位置/无序等超出局部工具时，继续本次密度或原生建模，不因模板限制而终止整项任务。选择候选后回到精修、加氢、A/B、官网 checkCIF 和中英文 Word 原主线。

`model-strategy` 可读取可复核的二维式描述 JSON，给出下一步，保持只读：

```text
python -B cairystal.py run model-strategy -- --directory CURRENT --stem case --elements C N O Cl --known-structure known.json --output NEW_ROUTE.json
```

`known.json` 包含 `source`（来源）、`connectivity_reviewed: true`（已有实际连接复核）、`graph`（现有 heavy-atom graph 格式，原子 id/element，键为 `[id1,id2,order]`）、`scope`（`whole_asymmetric_unit` 或 `selected_fragment`）。片段范围还需 `model_labels`。独立三维片段准备好后提供 `fragment_file`；路径可相对这个 JSON。片段原子 id/元素须与 graph 对应。

助手填写这些处理记录，客户不用学习 JSON。`connectivity_reviewed` 不能仅因文件存在就填 true。当前没有任意图片自动可靠地生成三维构象、判断全部锚点的保证；使用本次图与模型证据继续完成适用步骤。[片段定位详情](fragment-placement.md)

## English

Known-structure assistance applies to ordinary molecules and salts as well as coordination compounds, clusters and MOFs. Choose by rigidity, trustworthy current anchors and density support, not by material class. A 2D drawing provides connectivity, not the crystal conformation, coordinates, Z/Z′ or solvent stoichiometry.

Review the 2D interpretation, explicitly declare whole-asymmetric-unit versus selected-fragment scope, then prefer graph/element comparison when scoped heavy sites are already present. For an incomplete known rigid fragment, construct independent plausible 3D geometry and use current anchors with `fragment-place`. Extra sites call for composition/disorder review, not automatic deletion. Missing templates or anchors are assistant-owned preparation steps, not repeated customer consent requests.

The optional `--known-structure` JSON has `source`, `connectivity_reviewed`, `graph`, `scope`, and `model_labels` for a selected fragment; `fragment_file` refers to an independently prepared template whose IDs/elements agree with the graph. The command above is read-only routing. Scientific review and normal refinement, AB, authorized official checkCIF and bilingual delivery remain required; arbitrary-image-to-final-model automation is not claimed.
