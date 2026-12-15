# 组分核对和对照精修 / Fragment and proton controls

## 中文

无二维式时，在 `pipeline/first_model_trial/` 查看 `comparison.json` 的试算和 `decision.json` 的复核。原子编号可能变化，沿用每个试算的 `plan.rename`。不同空间群的提示分开保留。工作稿需说明假设，仅供本地研究。

- `fragments` 按聚拢后实际坐标逐组分检查连接、氢归属及可能的键价。只对已支持的一条反演自连接展开第二半，展开原子仅参与诊断。重复片段需逐原子核对元素、连接、氢数和对应键长。旧模型的指认冲突可被本轮对应结果澄清，但这不能确认成分、空间群或客体身份。
- `nitro_control` 比较芳环相连的 C(O)₂ 与 NO₂。要求本次输入允许 N、两个短且接近的端氧键、平面几何、多个近核正峰、没有金属配位或近距离供受体歧义。只有同权拟合、残余密度和片段键价共同支持才优先试用 N。保留原 C 方案和元素复核。负电荷位置仅表示一个共振式。
- `proton_controls` 用于部分有序四卤合锌盐。按 Zn(II) 假设及特殊位置的等价原子数计算整胞电荷。固定总氢数，逐一比较把一个质子移到唯一空闲环氮上的方案。原位置需有独立试算的差值峰支持，且原模型在所有同权比较中占优，方可按该假设生成本地工作稿。证据不一致时保留所有竞争方案。铜羧酸桥只作条件性电荷核算。
- `low_angle_evidence` 对照原始 HKL 和 FCF 的低角界限。仅在适用的中心对称结构中按对应空间群列出低角缺测指标，数量须与 910 B 相符。达到上述盐类条件且缺口不超过精修独立反射数的 1% 时，可保留该提示出本地草稿。不能判断缺测原因，不能改写测角范围或补造反射。

## English

Use `pipeline/first_model_trial/comparison.json` for same-data trials and `decision.json` for the assembled checks. Track each trial's `plan.rename`. Retain assumptions in any local draft.

- `fragments` checks connectivity, H parents and possible valence assignments per component. One supported inversion self-link can generate a second half for diagnosis only. Explicit repeat correspondences preserve elements, H counts, connectivity and similar distances. Keep unresolved alternative settings separate.
- `nitro_control` tests aromatic C(O)₂ versus NO₂ when N was supplied. Require two short comparable terminal bonds, planar geometry, near-site positive residuals and no competing metal or short donor contact. Keep both models. An improved same-weight refinement, residuals and valence can support a provisional N assignment. Charge localization is a resonance witness only.
- `proton_controls` compares fixed-H-count placements on selected ordered tetrahalozincate salts. Count special-site multiplicities under an explicit Zn(II) assumption. Each displaced proton must leave a positive peak near its previous position and the incumbent must win each same-weight fit. Preserve the charge and protonation review. Copper carboxylate bridges allow conditional bookkeeping only.
- `low_angle_evidence` lists missing low-angle indices for supported centrosymmetric settings only if the raw and FCF limits agree and the count matches 910 B. With the above salt checks, a gap up to 1% of unique refined reflections can permit a local draft with the warning. The cause remains unknown. Never change measured angles or invent intensities.
