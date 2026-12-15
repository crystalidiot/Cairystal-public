# 碳链分裂对照 / Carbon-chain trials

## 复核顺序

1. 只有 `next=review_chain_split` 时，按 `split_check` 和 `pipeline/first_model_trial/comparison.json` 复核。先看 `review_bonds` 两侧的元素、取代及两个构象的短接触。按 `labels` 和各次 `links` 对应原子。核对 `pending_H` 以及 `unassigned_initial` 中其他母原子。短键可能涉及键级或错误连接，不能按距离一律当作亚甲基。
2. `before/paired` 为氢数匹配的单位置对照，`after/paired` 为分裂候选。核对两支互补占有率及标准不确定度、H 的 PART 归属、热参数和差值图。比较局部 PLATON 警告。确认成分、电荷、氢及模型有依据后，才可在本次任务新建原生精修阶段继续。证据不足时保留原模型和对照。
3. 同一批反射上的拟合改善可能来自新增参数或限制。局部验证不代替官网报告。没有通过检查的候选会留下 `held` 或 `reason`。不要把未完成的 CIF 当作定稿。

## Scope and evidence

This branch adapts the grouped displacement-axis idea of Cairystal D 0.58 without a desktop dependency. Ordinary graph and symmetry paths take precedence. For a single hydrogen-free anisotropic model (8–80 sites, 0.09 ≤ observed R1 < 0.18), screen only internal acyclic C segments, unambiguous general positions, original HKLF 4, no >5σ absence conflicts. The bounds are trial heuristics, not chemical criteria.

The local screen tests at most four placements for one chain region. Correlated principal axes suggest offsets about the original centroid, including alternative signs and sometimes one additional site. SHELXL refines complementary PART populations with local SIMU and paired 1–2/1–3 SADI. No targeted DFIX, OMIT or symmetry change. Optional CH2 tests require supporting geometry in both parts and a new matched single-site control. Compare the same HKL, weights and weighted H count. Recheck convergence, contacts, populations and residual extrema after assembly.

Read `comparison.json` under `pipeline/first_model_trial`. Map original labels via `labels` and `links`. Review `review_bonds`, `pending_H`, `unassigned_initial`, both PARTs, short contacts, charge, H inheritance, occupancy uncertainties, maps and local alerts. Inspect `before/paired` and `after/paired`. Lower in-sample R values with extra parameters do not establish disorder. Continue in a separate native stage only with chemical support. Neither model is a final delivery.
