# 已知片段定位 / Known-fragment placement

当预期化学连接已知、初解已有两个或更多可信锚点，但缺少刚性片段的部分重原子时，使用 `fragment-place`。它把独立构造的片段放入当前晶胞，检查当前差值峰、周期/对称接触，再用同一 HKL 和权重做 SHELXL 对照。不是所有结构的必经步骤，不替代现有 graph-assignment，也不是在全晶胞内盲搜整个分子的求解器。

## 输入和命令

准备当前运行的 `case.res`、配对 `case.cif`、原 `case.hkl`，以及 `fragment.json`。CIF/RES 中的原子、晶胞和波长须配对；有嵌入 HKL 时校验一致性。RES 尾部 Q 峰来自这份当前模型。软件路径来自本机 profile。

```text
python -B cairystal.py run fragment-place -- --base CURRENT_BASE --fragment fragment.json --output NEW_TRIAL --shelxl PATH_TO_SHELXL --max-candidates 4 --cycles 12
```

不提供 `--shelxl` 时只生成候选 INS 和证据。输出目录不得已存在、覆盖或嵌套在输入目录内。工具不上传、不改原数据；保留全部候选、拒绝原因、命令、日志、哈希和耗时。原始 HKL、晶胞、空间群、权重、OMIT 等原有控制不变；不自动添加 DFIX/SIMU 或 OMIT。

片段 JSON 字段：

- `schema: 1`，`provenance`：二维式/已知化学来源及理想三维几何的生成方式。不能把参考答案坐标伪装成独立模板。
- `atoms`：每个原子的 `id`、`element`、`cart_A: [x,y,z]`；新增原子还需未使用的 SHELX `label`。Cartesian 坐标只表示片段内部形状，不是待测晶胞中的已知位置。
- `bonds`：模板 id 对，明确连接关系；当前版本不从原子间距离自动推定化学身份。
- `anchors`：`{"id":"a1","model":"C1"}` 等映射。可指定当前空间群中的 `symmetry` 和整数晶格 `shift`；未指定 shift 时相对首锚点选最近周期像。长片段跨晶胞时显式提供像并复核。

三个及以上非共线锚点用 proper Kabsch 配准，不镜像模板；两个锚点先对齐轴，再搜索绕轴角度。粗角网格由 Q 峰引导的角度补充。默认每个新增片段至少 60% 原子需要不同 Q 峰支持，0.5 Å 匹配半径；峰高阈值 0.2 e/Å³ 是本工具的候选筛选参数，**不是正确结构的通用标准**。没有足够峰时记录 `no_supported_pose`，可用本次完整密度图和原生建模继续，不能就此判定分子不存在。

## 使用范围与复核

当前支持单个连通刚性重原子片段、2–8 个满占据一般位置锚点；新增原子 ISO 起步，SFAC 只取已配置元素。部分占据/PART、特殊位置、柔性扭转、共价连接的未知身份、ABIN/TWIN 耦合试修需要对应工具/原生分支，不能把这个局部 helper 的边界当成整个任务失败。

Q 峰是截断、有模型相位偏差的列表，不能当作连续完整密度图。模板只能约束假设，不能凭几何“造出已确认原子”。候选试修不自动宣称化学正确；检查键连、计量/电荷、ADP、差值密度及模板键是否保留。输出 `lowest_R_trial` 只是排序，不是接受决定；失败/未验证的 A/B 写 null。

选择有证据的模型后，继续正常各向异性/加氢/权重精修和本地 A/B 检查。以已有当前模型复核记录调用 `autorun continue-native` 接回同任务；保持同一 HKL，不重做初解。随后执行授权范围内的 IUCr 官网 checkCIF 和中英文 Word，见 [原生续接](adaptive-science.md)。筛选目录里的 CIF 只是试修产物，不称为最终交付。

## 实测范围

2026-12-02 初版采用自己先前生成的两份模型做受控删原子恢复：理想苯环（两个/三个锚点）和理想高氯酸根。已删坐标只由试验评估器在候选生成后读取，工具只读截断模型、当前峰和理想模板。这不是未见结构盲测，也不证明已解决通用 MOF/团簇或柔性片段定位。真实时间和误差见维护试验记录，不把局部步骤几秒宣传成整颗结构几秒完成。

## English

Use `fragment-place` for a known rigid heavy-atom fragment missing from the current partial model, with 2–8 explicit, trustworthy full-occupancy general-position anchors. Supply independently constructed Cartesian template geometry, connectivity and provenance; never disguise held-out/reference coordinates as an independent chemical prior. This is an optional local candidate tool, not a whole-cell molecular-replacement solver.

Three or more non-collinear anchors establish a proper rigid fit; two anchors leave an axial rotation searched using a coarse grid and current Q-peak directions. Current periodic/symmetry contacts reject collisions and special-position additions. Peak evidence is truncated and phase-biased. Default support thresholds are search heuristics, not universal scientific validation. Lack of a supported pose calls for current-density/native modeling, not a declaration that the fragment is absent.

The command above generates new INS files and optionally runs baseline/candidate SHELXL screens. It keeps the original inputs, all candidates and failures, commands, hashes and timings. Newly added sites begin isotropic; no implicit restraints or reflection omissions are introduced. Inspect chemistry, occupancy, displacement parameters, residual density and retained connectivity before selecting a candidate. Lowest R is not acceptance. Partial occupancy, flexible torsions, special-position construction and mask/twin coupling require other tools or an explicit native branch.

After review, continue the selected model through ordinary refinement and `autorun continue-native`, retaining local AB diagnostics, authorized exact-CIF IUCr verification and bilingual Word delivery. Screening CIFs are not final deliverables. Initial validation is controlled deletion/recovery on two previously generated models, not an unseen blind benchmark or a general MOF/cluster success claim.

普通小分子/配体的二维式接入见 [known-structure routing](known-structure-routing.md)。

两种模型需要比较坐标 RMSD 时，记录用于叠合的锚点、参与统计的匹配原子及数量。必要时在同一主体叠合下分别报告主体与柔性链的偏移；没有一一对应的客体或替代位置另列。

When comparing coordinate RMSDs, record the alignment anchors, matched atom identities and count. Use the same core alignment to describe core and flexible-fragment displacement separately. List unmatched guest sites and alternative conformers separately.
