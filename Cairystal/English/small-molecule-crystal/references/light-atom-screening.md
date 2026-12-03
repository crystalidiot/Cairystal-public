# C/N/O 比较的提前停止 / Early exit for C/N/O contrasts

`chemistry-screen` 默认 `--comparison-policy adaptive`：先做与候选相同轮数的未改基线，再按**本轮基线**的有符号差值密度、热参数与局部几何筛选位点。通过筛选的普通位点不继续逐个做 C↔N↔O 试修；有疑点或证据缺失的位点保留比较。筛选不改变元素，不确认质子化，也不代替化学图核对。

```text
python cairystal.py run chemistry-screen -- --run PIPELINE --source STAGE --name types01
python cairystal.py run chemistry-screen -- --run PIPELINE --source STAGE --name types02 --force-sites N1 O2
python cairystal.py run chemistry-screen -- --run PIPELINE --source STAGE --name full01 --comparison-policy exhaustive
```

每次使用新名字，保留前后结果。`exhaustive` 恢复旧版支持范围内的全量比较；相关多位点替换仍需另提方案。`--force-sites` 只接收当前模型的 C/N/O 标签。

## 当前筛选范围与依据

- 现有元素比较入口针对无氢、一般位置、完整占有的模型。新提前停止目前限于已收敛、无 NPD、各向异性的普通轻元素中心对称结构。重原子、非中心对称、无序、特殊位置、孪晶、ABIN、约束或限制耦合等不使用这个捷径，原有路线继续。
- 从基线副本运行 **L.S. 0 + LIST 6**，核对原子参数和 HKL 未变，再重建正负差值密度。Q 峰列表没有峰，不等于附近没有负洞。检查重建图与原生峰值的尺度；失败保留全量比较。正式输出的 LIST 4 不变。
- 暂定工程筛选值集中在 `assets/light-atom-screening.json`：原子中心 0.25 Å 内的差值密度绝对极值不高于 `min(0.30 e Å⁻³, 3σmap)`，原子中心本身不高于 `min(0.20 e Å⁻³, 3σmap)`；图 RMS 不高于 0.15 e Å⁻³。相邻 C/N/O 的 Ueq 中位数比值在 0.75–1.33，热椭球主轴均方根比不高于 2.5，还需通过局部几何及现有初解筛查。具体分辨率、完整度与收敛限值也在同一配置文件。
- **这些不是 IUCr 的元素正确性标准，也没有跨化学类型校准。** 阈值仅降低本轮普通位点的比较优先级。未加氢模型的缺氢/成键残差可能保留较多比较，这是允许的结果。中心小球的检查不等于整个分子密度检查；最终仍查全图、化学、氢、占有率和 A/B。
- 有预期结构、价态、电荷、键级或后续氢键/ADP/密度矛盾时，重新比较受影响位点；不能引用旧筛选结论拒绝修正。程序不缓存跨模型判定，每轮从新基线取证。氧配体组合假设不因单原子筛选被跳过。

## 输出与交接

`result.json` 保留原候选列表、实际比较列表、跳过数量、逐位点原因、基线/候选指标与耗时。`screening/` 保留哈希、诊断 INS/RES/FCF、密度图和参数。缺证据、程序失败、图不适用时 `fallback_exhaustive`，不得据此删除原候选。

即使全部普通位点都跳过，`screened_no_contrasts_needed` 也只表示本次无需更多单点对照。助手继续确定化学连接和加氢，再走原精修、本地 A/B、已授权 IUCr 官网验证、中英文 Word 和交付。该状态不是最终结构正确或交付完成。

## English

The default `adaptive` policy defers single-site C/N/O contrasts only when current signed difference density, ADPs and local geometry jointly pass provisional bounds. It does not relabel atoms or certify identity, bond order or protonation. `--comparison-policy exhaustive` restores the previous supported contrast list; `--force-sites` retains specified current C/N/O labels. Correlated group hypotheses are never removed by a single-site shortcut.

This release limits the shortcut to converged, unrestrained, H-free, general-position full-occupancy anisotropic light-element centrosymmetric models. Unsupported or failed diagnostics retain exhaustive comparison. A separate zero-cycle LIST 6 export preserves the current atom parameters and HKL; native/map scaling and input hashes are checked. Final LIST 4 outputs are unchanged. All numerical screening bounds are in `assets/light-atom-screening.json`; they are engineering parameters, not IUCr correctness thresholds or cross-chemistry validation.

Missing H/bond density can keep normal sites in the comparison list. The 0.25 Å core test is not a whole-molecule density examination. Revisit assignments when chemical/charge/bonding or subsequent H/ADP/density evidence conflicts; no cross-model decisions are cached. Keep normal refinement, full-map and A/B review, authorized official checkCIF, bilingual Word and delivery. Timings for this helper must not be reported as complete-workflow speed or measured Token savings.
