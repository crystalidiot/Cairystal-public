# 验证 / Validation

2026-12-15 · 0.3.18-preview

中英文公开目录各重新通过 1694 项软件测试（1671 项核心测试、23 项本地服务测试）。源码与选定本地封存清单一致；技能格式、版本、首页、更新记录和安装包完整性另行核对。

The reviewed Chinese and English distribution trees each passed 1694 software tests: 1671 core tests and 23 local-service tests. Runtime and test Python match the sealed selected source. Skill format, versions, homepages, release notes and archive integrity are checked separately.

测试数不是晶体数量或科学正确率。本次打包发布未进行额外的晶体计算或官网上传，不使用局部试验耗时宣称全流程提速。科学候选仍需结合当前数据判断，分裂候选仍需核实连接、键级和氢。

Test counts do not measure the number of crystals or scientific correctness. Publication performs no additional crystal calculations or official submissions and makes no whole-workflow speedup claim. Scientific candidates require current evidence; split models still need connectivity, bond-order and hydrogen checks.

可选的 SMILES 独立构象生成助手需要另装 RDKit，其执行不在本轮回归覆盖内。主体运行依赖与既有版本相同；第三方程序均不随包分发。WorkBuddy、飞书尚未完成端到端认证。

The optional SMILES conformer helper requires separately installed RDKit; execution of that helper is outside this regression scope. Other runtime dependencies are unchanged and scientific program binaries are not bundled. WorkBuddy and Feishu end-to-end execution remains unverified.
