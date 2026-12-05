# 溶剂模板与已有 RESI 模型的续修 / Solvent residues

在差值图和化学信息支持溶剂身份后调用。模板含有独立生成的理想重原子构象、局部原子名、键连和候选加氢方式。每个晶体中的原点、取向、构象、无序比例及氢键环境由该晶体决定。

### 醇和多元醇 / Alcohols

| 中文 | CLI key | RESI | 分子式 / Formula |
|---|---|---|---|
| 甲醇 | methanol | MEOH | CH4O |
| 乙醇 | ethanol | ETOH | C2H6O |
| 正丙醇 | propan_1_ol | NPRO | C3H8O |
| 异丙醇 | propan_2_ol | IPRO | C3H8O |
| 正丁醇 | butan_1_ol | NBUO | C4H10O |
| 叔丁醇 | tert_butanol | TBUO | C4H10O |
| 乙二醇 | ethylene_glycol | ETGL | C2H6O2 |

### 酯和酮 / Esters and ketones

| 中文 | CLI key | RESI | 分子式 / Formula |
|---|---|---|---|
| 乙酸乙酯 | ethyl_acetate | ETOA | C4H8O2 |
| 乙酸甲酯 | methyl_acetate | MEOA | C3H6O2 |
| γ-丁内酯 | gamma_butyrolactone | GBL | C4H6O2 |
| 丙酮 | acetone | ACTN | C3H6O |
| 2-丁酮 | butan_2_one | MEK | C4H8O |

### 醚 / Ethers

| 中文 | CLI key | RESI | 分子式 / Formula |
|---|---|---|---|
| 乙醚 | diethyl_ether | ET2O | C4H10O |
| 四氢呋喃 | thf | THF | C4H8O |
| 1,4-二氧六环 | dioxane_1_4 | DIOX | C4H8O2 |
| 乙二醇二甲醚 | dimethoxyethane_1_2 | GLYM | C4H10O2 |
| 甲基叔丁基醚 | methyl_tert_butyl_ether | MTBE | C5H12O |

### 酰胺及其他极性溶剂 / Amides and other polar solvents

| 中文 | CLI key | RESI | 分子式 / Formula |
|---|---|---|---|
| N,N-二甲基甲酰胺 | dmf | DMF | C3H7NO |
| N,N-二甲基乙酰胺 | dimethylacetamide | DMAC | C4H9NO |
| N,N-二乙基甲酰胺 | diethylformamide | DEF | C5H11NO |
| N-甲基吡咯烷酮 | n_methyl_2_pyrrolidone | NMP | C5H9NO |
| 二甲基亚砜 | dmso | DMSO | C2H6OS |
| 乙腈 | acetonitrile | MECN | C2H3N |

### 芳香烃、芳杂环 / Arenes and heteroarenes

| 中文 | CLI key | RESI | 分子式 / Formula |
|---|---|---|---|
| 苯 | benzene | BENZ | C6H6 |
| 甲苯 | toluene | TOL | C7H8 |
| 邻二甲苯 | ortho_xylene | OXYL | C8H10 |
| 间二甲苯 | meta_xylene | MXYL | C8H10 |
| 对二甲苯 | para_xylene | PXYL | C8H10 |
| 吡啶 | pyridine | PYRD | C5H5N |

### 卤代烃 / Halogenated solvents

| 中文 | CLI key | RESI | 分子式 / Formula |
|---|---|---|---|
| 二氯甲烷 | dichloromethane | DCM | CH2Cl2 |
| 氯仿 | chloroform | CHCL | CHCl3 |
| 1,2-二氯乙烷 | dichloroethane_1_2 | EDCL | C2H4Cl2 |
| 氯苯 | chlorobenzene | CLBZ | C6H5Cl |
| 邻二氯苯 | ortho_dichlorobenzene | ODCB | C6H4Cl2 |

### 烷烃 / Alkanes

| 中文 | CLI key | RESI | 分子式 / Formula |
|---|---|---|---|
| 正戊烷 | pentane | PENT | C5H12 |
| 正己烷 | hexane | HEXN | C6H14 |
| 正庚烷 | heptane | HEPT | C7H16 |
| 环己烷 | cyclohexane | CYHX | C6H12 |

二甲苯请指明邻、间或对位；石油醚是混合物，需另行确认晶体中的组分。水沿用水氢流程：从差值峰和供受体位置建立候选，已有水氢可用 `water-h-trials` 检查方向。吡啶等模板采用表中所列的中性分子，带电或配位时请结合化学环境复核。

Use an isomer-specific xylene name. Verify protonation, solvent identity and any metal coordination against this specimen. Water uses the existing hydrogen-evidence workflow and the water-H orientation tool.

从技能根目录使用当前 Python。List prints the exact site order for each template.

```console
python cairystal.py run resi-solvents -- list
python cairystal.py run resi-solvents -- template THF --number 3 --model host.res --coordinates thf_fractional.json --output solvent3.inc
python cairystal.py run resi-solvents -- template THF --number 3 --model host.res --coordinates thf_fractional.json --into-model --output working.ins
python cairystal.py run resi-solvents -- refine --model working.res --hkl data.hkl --profile machine.json --output solvent_run
```

坐标 JSON 是按模板原子顺序排列的分数坐标数组。也可以用 `--origin x y z` 产生以该分数坐标为中心的理想初始片段。将片段置于派生 INS 的 HKLF 之前，核对整个晶胞的 UNIT、周边接触和残余密度。默认一般位置、全占有。分裂位置按需要传入 `--part` 和 SHELXL 编码的 `--sof`，逐份构象核对占有率与多重性。每份模板使用新的编号。已有模型中的同一编号可有多个 PART，原子身份由局部标签和编号共同确定。

已有 THF、DCM 等编号组名称和局部标签匹配时可自动加氢；有不同命名或分裂组时，使用 `--plan mapping.json`。例如二氯甲烷的重原子顺序是 Cl、C、Cl：

```json
{"groups":[{"number":4,"solvent":"DCM","labels":["CL1A","C1A","CL2A"]},{"number":4,"solvent":"DCM","labels":["CL1B","C1B","CL2B"]}],"hydrogens":[{"site":"C5_7","hfix":23}]}
```

正、负 PART 沿用源模型。标签可在不同编号内重复。工具检查重原子匹配、局部连接、HFIX 子原子、距离、占有率及与实验 HKL 的配对。已有骑乘氢会保留；预先存在的 HFIX 先由 SHELXL 展开。SHARED 或特殊位置上的氢、部分缺失的同组氢及未定的水氢取向需要单独检查。醇羟基须检查供受体与差值密度，再用 `--hydroxyl` 比较试算。对含 RESI 的模型保留局部标签和限制指令，在 CIF 表中按元素排序。

续修命令会在派生 INS 中请求 ACTA 与 LIST 4，保留原有 ACTA 的参数。若工作模型显式设为零轮，执行 refine 时会改做 10 轮，转换记在 hydrogen_plan.json。

The refine command requests CIF and structure-factor output on the working copy. An explicit zero-cycle geometry instruction becomes ten refinement cycles and is recorded in the hydrogen plan.

To finish, add `--finish --profile machine.json --review review.json --data-dir specimen` to the refine command. Use the same current-model chemistry review as the standard `complete` tool. Add `--local-only` for local checks, or `--authorize-iucr-upload` with specimen-specific permission to request the official PDF and both Word reports. The result records the paired refined stage and finishing status separately. An unresolved model or report stays available for review. The standalone `deliver` tool can use a previously paired bundle and matching experimental metadata.

For existing non-catalogue residues, supply an explicit reviewed parent/HFIX map or continue a hydrogenated model with the standard complete tool. Sites on a symmetry element, restrained independent H atoms, hydroxyl directions, and alternative orientations need specimen-specific evidence. The template catalog describes a starting pose for each solvent. Real-case validation on two solvent types is recorded per release.
