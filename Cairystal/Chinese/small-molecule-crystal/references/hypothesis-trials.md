# 自动候选对照 / Automatic model comparisons

入口仍为 `autorun`。仅在有可信的重复分子二维式、要求加氢、原主线没有选定模型且符合以下条件时触发。所有步骤使用本轮原始 HKL，没有跨样品坐标、自动 OMIT、SQUEEZE、上传或自动采用。软件条件和筛选阈值用于安排对照，不能代替科学判断。

## 读哪个文件

- `auto_graph/hypotheses/comparison.json` 记录全部尝试、失败原因、固定权重和调权过程。先看 `status`、`scope`、`before` 和 `after`。
- `before/paired` 保留原模型或同一套加氢后不含孪晶的模型。`after/paired` 保存经过原生重算和聚拢复查的候选。两处均使用同一实验信息核对并由本机 PLATON 检查。
- `candidate_for_review` 表示有候选可复核。仍需根据晶体和数据判断，再接回原生模型交付流程。如果自动对照失败，原始位点简报和每次精修均保留。
- 对照中的 `fraction` 在无序分支指第一组分的自由变量，在孪晶分支指第二个晶畴的 BASF。两者不可混用。

## 两种受支持的情况

1. 当同一碳的位移异常、分裂提示和近负峰同时出现，检查对应的独立分子中是否有更有序的饱和环状端基。仅支持通过含氧连接段相接的有限碳片段。按几何偏差、手性和差值峰筛查刚体旋转，最多 4 个位置试算和 2 个全各向异性对照。部分占有率联动，氢按各自母原子生成。比较 SADI、局部 SIMU 对几何的影响，特别注意次组分热参数和过度限制。限制后的键长不能单独用作分裂证据。
2. 两至四个重复分子的中性芳环 C/N 候选都接近停滞且拟合差，给各方案分别加氢。只在普通 P -1、HKLF 4 下检查两轴互换。按分辨率分组比较剩余强度与互换后计算强度的对应关系。各方案一致支持时才试算 TWIN/BASF。需同时检查氮周围键长、相对热参数与残差。此筛查与 PLATON TwinRotMat 独立。模型假设反射完全重叠，不能据此确认重叠范围或把 BASF 当作实测体积分数。核查原始衍射帧、积分、分裂峰和可能的 HKLF 5 处理。

## English

The standard autorun route creates a comparison only for an unresolved, expanded supplied graph with hydrogen construction enabled. Open `auto_graph/hypotheses/comparison.json` and its `before/paired` and `after/paired` native models. The local PLATON counts apply to those CIFs. They are independent of IUCr submission. No automatic adoption, reflection rejection, solvent masking or external upload occurs.

- For a correlated split signal near a strained terminal carbocycle, the runner rotates a more ordered peer from the same model. It checks difference peaks, chirality, linked PART populations, parent H counts, 1,2/1,3 SADI restraints, local SIMU restraints and the quality of the anisotropic fit. Inspect remaining peaks and the weaker component. Restrained distances alone cannot validate a split.
- For comparable neutral aromatic CN assignments with poor common fit, each receives its own hydrogen treatment. For P -1 HKLF 4 only, an independent signed axis exchange screen uses two resolution bands. A supported two-domain trial is an approximate full-overlap model. Review raw frames and integration before interpreting BASF or choosing HKLF 5. The recorded fraction is the second domain scale here and the first population variable for the split branch.

Keep the initial data and all attempts. If the status is `candidate_for_review`, check geometry, ADPs, the physical assumptions and local alerts before resuming the native delivery path.
