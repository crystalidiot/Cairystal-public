# Cairystal

[English](README.en.md)

Cairystal 为具备本地文件和程序执行能力的 AI 助手提供小分子单晶结构求解、精修、checkCIF 验证及中英文报告工作流。可交给 ChatGPT/Codex、WorkBuddy 或连接 Windows 执行端的助手使用；第三方晶体学软件需另行安装。

**当前版本：0.3.10-preview（2026-12-03）。** 本仓库公开提供完整 skill，采用[非商业学术使用许可 1.1](LICENSE)，不是允许自由商用、修改和再分发的开源许可证。平台和第三方许可例外仍适用。

## 下载与安装

- [完整安装与分享包](downloads/Cairystal-0.3.10-preview-public-academic.zip) · [版本下载页](https://github.com/crystalidiot/Cairystal-public/releases/tag/v0.3.10-preview)
- [中文技能导入 ZIP](downloads/Cairystal-zh-CN.skill.zip) · [English import ZIP](downloads/Cairystal-en.skill.zip)
- [安装指南](Cairystal/INSTALL.md) · [中文交接](Cairystal/交接说明.md) · [平台能力要求](Cairystal/跨平台使用.md) · [SHA256](downloads/SHA256.json)

完整解压后先阅读 INSTALL.md，运行 `python -B verify_package.py`，再安装依赖、生成本机配置并运行 doctor。单语言 ZIP 只导入技能资源，不会安装 SHELX/PLATON 或建立本机连接。

直接克隆仓库时，进入 `Cairystal` 目录运行完整性校验。中文 skill 位于 [Cairystal/Chinese/small-molecule-crystal](Cairystal/Chinese/small-molecule-crystal/SKILL.md)，英文位于 [Cairystal/English/small-molecule-crystal](Cairystal/English/small-molecule-crystal/SKILL.md)。选择一套完整目录，不要只复制 SKILL.md。

## 使用

在所选 skill 目录运行：

```text
python -B cairystal.py version
python -B cairystal.py workflow
python -B cairystal.py list
```

70 个工具按证据调用。化学合理性和当前衍射证据优先，不能用低 R 或零 A/B 代替科学判断。新任务记录原始数据目录，报告续接可自动 QA 并发布客户文件夹。同任务报表复用仍核对全部页面与数值；官网报告须匹配最终 CIF。

本版统一使用 cairystal.py 入口与 release_info.json 版本信息，主线和工具路线共用一份定义。默认 autorun 标准模式；需要快速工作模型时显式使用 fast，旧版下载保留。70 个工具和科学检查保留。回归测试不等于真实晶体正确率。WorkBuddy、飞书尚未完成端到端认证。[验证范围](Cairystal/VALIDATION.md) · [本次分发核查](docs/PUBLIC_REVIEW.md)

## 许可与反馈

仅在许可证允许范围内使用。商业使用、修改和再分发须另获授权，第三方组件保留各自权利。[第三方声明](THIRD_PARTY_NOTICES.md) · [隐私说明](PRIVACY.md)

本项目含 AI 辅助编写的代码与文档。反馈前请移除未公开晶体数据和凭据。联系：caizhuoerr@qq.com；微信 crystal-idiot。

## 本次更新

[更新记录](CHANGELOG.md)：入口与版本统一、主线/工具衔接、重复 SOP 合并。保留精修、AB 检查及经授权的 IUCr 验证；快速得到工作模型不等于已经达到发表标准。安装后先生成本机 profile，不复用作者电脑配置。


交付完成后自动同步任务状态；重复续跑不会重新解结构或上传。旧版任务只需使用状态恢复命令，详见 [delivery state recovery](Cairystal/Chinese/small-molecule-crystal/references/delivery-state-sync.md)。

Completed helper delivery now synchronizes the coordinator and page. Repeated resume verifies the existing files without re-solving or re-uploading. The previous release remains available.


本版新增普通小分子的二维结构辅助分流，并包含已测试的局部片段定位和轻原子筛选。原子齐全时优先匹配/指认；缺刚性片段时按锚点和本次密度试修。不是任意二维图片自动生成最终晶体结构。每次更新的日期和内容见 [CHANGELOG](CHANGELOG.md)。

This release routes supplied 2D chemistry for ordinary molecules as well as extended structures, and includes local anchored fragment placement and light-atom triage. Complete scoped models prefer graph/element comparison; incomplete rigid fragments use current anchors/density and native trials. Arbitrary-image-to-final-model automation is not claimed.


2026-12-03 / 0.3.7：新增有界自动无序分支，支持经二维图确认的长链重建、同晶胞高对称筛查和镜面叔丁基候选；本轮镜面例改善，但长链和团簇仍有未解决问题，不能承诺通用无序成功率。完整日期与更新内容见 CHANGELOG。

2026-12-03 / 0.3.7: bounded chain, same-cell symmetry and mirror tBu comparisons are connected to the mainline. One mirror example improved; chain and cluster remain partial. No universal disorder success rate is claimed.


2026-12-04 / 0.3.10-preview

已完成产物用 export 直接整理：一次源文件指纹核对、复制后核对，支持多个目标和同目标重复调用。无需重解、重传、重建报表或反复逐页检查。AB 单列为科学问题，正常交付诊断文件；内容/对应关系/版面错误仍需处理。两套既有真实交付的整理实测约 0.90–0.94 秒降到 0.38–0.39 秒；仅为文件整理耗时，不是结构解析全流程加速。


2026-12-04 / 0.3.10-preview

合并唯一图匹配的元素/标签/加氢准备；将必要改名并入权重精修，模型稳定时有据停止追权重；异常候选去重并保留未运行方案；旋转网页改为选配。化学判断、官网含结构因子验证及中英文 Word 保留。两套输入各做新旧从头求解；高氯酸盐官网外耗时约 37.94→36.20 秒，但官网等待增加使总耗时 120.56→148.63 秒，不能声称普遍全流程提速。第二组有边界接触和收敛介入，保留 C 警告及限制。


2026-12-05 / 0.3.10-preview

官网默认只下载 checkCIF PDF，不再等待 ckf.html；含结构因子验证、PDF 结构因子确认与 A/B 解析、中英文 Word 均保留。增加无损压缩响应、分段计时及完整/部分回执复用，POST 结果不明时不重复上传。两份既有 CIF 未改动、未重新求解精修，各提交一次后新旧下载流程共用回执；V26 下载 47.86→4.39 秒，P71 272.76→10.68 秒。此为官网回执后的下载阶段，不是结构解析总耗时。
