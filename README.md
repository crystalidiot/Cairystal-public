# Cairystal

[English](README.en.md)

Cairystal 为具备本地文件和程序执行能力的 AI 助手提供小分子单晶结构求解、精修、checkCIF 验证及中英文报告工作流。可交给 ChatGPT/Codex、WorkBuddy 或连接 Windows 执行端的助手使用；第三方晶体学软件需另行安装。

<!-- cairystal:release:start -->

**当前版本：0.3.18-preview（2026-12-15）。**

## 最新更新

没有二维结构式时，可根据连接和差值峰试加氢、核对元素及独立片段。新增 symmetry-screen 检查空间群与消光证据。对疑似无序的碳链，自动比较分裂范围和方向，保留单位置对照，列出待复核的键和氢。

[完整更新记录](CHANGELOG.md)

<!-- cairystal:release:end -->

[查看 0.3.17 → 0.3.18 的全部改动和实测范围](docs/releases/0.3.18-preview.md)

本仓库公开提供完整 skill，采用[非商业学术使用许可 1.1](LICENSE)，不是允许自由商用、修改和再分发的开源许可证。平台和第三方许可例外仍适用。

## 下载与安装

- [完整安装与分享包](downloads/Cairystal-0.3.18-preview-public-academic.zip) · [版本下载页](https://github.com/crystalidiot/Cairystal-public/releases/tag/v0.3.18-preview)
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

72 个工具按证据调用。化学合理性和当前衍射证据优先，不能用低 R 或零 A/B 代替科学判断。新任务记录原始数据目录，常规交付直接生成中英文表格并保存到客户文件夹。同任务产物未变时复用既有核查记录，避免重复生成和检查；官网报告须匹配最终 CIF。

新任务使用 `autorun`，已有任务用原版本续跑。没有二维式时可先查看 [加氢与元素试算](Cairystal/Chinese/small-molecule-crystal/references/riding-evidence.md)。要单独检查空间群，参照 [symmetry-screen 示例](Cairystal/Chinese/small-molecule-crystal/references/symmetry-trials.md)。若返回 `review_chain_split`，按[碳链分裂对照](Cairystal/Chinese/small-molecule-crystal/references/chain-axis-trials.md)核实氢、键级和占有率。

WorkBuddy、飞书尚未完成端到端认证。[验证范围](Cairystal/VALIDATION.md) · [本次分发核查](docs/PUBLIC_REVIEW.md)

## 许可与反馈

仅在许可证允许范围内使用。商业使用、修改和再分发须另获授权，第三方组件保留各自权利。[第三方声明](THIRD_PARTY_NOTICES.md) · [隐私说明](PRIVACY.md)

本项目含 AI 辅助编写的代码与文档。反馈前请移除未公开晶体数据和凭据。联系：caizhuoerr@qq.com；微信 crystal-idiot。
