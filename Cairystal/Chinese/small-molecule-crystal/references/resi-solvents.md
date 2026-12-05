# 溶剂模板与已有 RESI 模型的续修 / Solvent residues

在差值图和化学信息支持溶剂身份后调用。模板含有独立生成的理想重原子构象、局部原子名、键连和候选加氢方式。每个晶体中的原点、取向、构象、无序比例及氢键环境由该晶体决定。

| 溶剂 | RESI class | 溶剂 | RESI class |
|---|---|---|---|
| 甲醇 methanol | MEOH | 乙醇 ethanol | ETOH |
| 乙醚 diethyl ether | ET2O | 四氢呋喃 tetrahydrofuran | THF |
| 乙腈 acetonitrile | MECN | 二氯甲烷 dichloromethane | DCM |
| 氯仿 chloroform | CHCL | 丙酮 acetone | ACTN |
| 二甲基甲酰胺 | DMF | 二甲基亚砜 | DMSO |
| 甲苯 toluene | TOL | 正己烷 n-hexane | HEXN |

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

To finish, add `--finish --profile machine.json --review review.json --data-dir specimen` to the refine command. Use the same current-model chemistry review as the standard `complete` tool. Add `--local-only` for local checks, or `--authorize-iucr-upload` with specimen-specific permission to request the official PDF and both Word reports. The result records the paired refined stage and finishing status separately. An unresolved model or report stays available for review. The standalone `deliver` tool can use a previously paired bundle and matching experimental metadata.

For existing non-catalogue residues, supply an explicit reviewed parent/HFIX map or continue a hydrogenated model with the standard complete tool. Sites on a symmetry element, restrained independent H atoms, hydroxyl directions, and alternative orientations need specimen-specific evidence. The template catalog describes a starting pose for each solvent. Real-case validation on two solvent types is recorded per release.
