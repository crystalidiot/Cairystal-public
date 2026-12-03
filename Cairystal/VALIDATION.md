# 验证范围 / Validation scope

2026-12-03：中英文各 1394 项软件回归通过；其中 5 项本地 HTTP 测试受沙箱端口限制，按原测试单独重跑通过。新增 15 项覆盖几何、特殊位置计数、候选质量和不适用分支。

三种真实开发样品从原始数据与二维图重新求解，不读取参考三维模型：长链、镜面叔丁基 MOF、金属团簇。镜面例从 2A/11B 改善至 0A/2B（本地 PLATON）；长链仍有异常短键，新候选被拒绝；团簇主体候选稳定，但客体与残余密度问题保留。三者都不是经参考评分确认的正确解析。

自动分支局部计时不是完整解析或交付时间；没有真实 Token 计数。原始 HKL 保留，原始输入和旧稳定版本哈希复核。原有精修、官网 checkCIF 和中英文 Word 代码经过回归，本轮没有新官网上传或 Word 交付。不能把软件测试通过或候选收敛说成新的正式晶体交付。

Three reused development specimens were independently re-solved from raw diffraction plus 2D priors without reference coordinates. The mirror example improved; chain and cluster remained partial. Software regressions include delivery paths, but no new IUCr upload or Word documents were generated for this change. Local branch seconds are not total turnaround or measured token savings. Runtime Python matches sealed source; source/archives/notices are checked. No specimen data, models, private reports or native executables are distributed. Previous releases and academic licence 1.1 are preserved.
