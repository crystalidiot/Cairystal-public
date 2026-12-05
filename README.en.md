# Cairystal

[中文](README.md)

Cairystal provides small-molecule crystal solving, refinement, checkCIF and bilingual reporting workflows for assistants with local file and process access, including ChatGPT/Codex, WorkBuddy and agents connected to a Windows execution host. Install scientific programs separately.

**Version: 0.3.10-preview (2026-12-03).** This public source repository uses [Noncommercial Academic Use License 1.1](LICENSE). It is not a permissive open-source licence. Platform, statutory and third-party exceptions remain applicable.

## Download and setup

- [Complete package](downloads/Cairystal-0.3.10-preview-public-academic.zip) · [Release](https://github.com/crystalidiot/Cairystal-public/releases/tag/v0.3.10-preview)
- [Chinese import ZIP](downloads/Cairystal-zh-CN.skill.zip) · [English import ZIP](downloads/Cairystal-en.skill.zip)
- [Installation](Cairystal/INSTALL.md) · [Handoff](Cairystal/HANDOFF.en.md) · [Host requirements](Cairystal/跨平台使用.md) · [SHA256](downloads/SHA256.json)

Extract the complete package, read INSTALL.md and run `python -B verify_package.py`. Install dependencies, generate a local profile and run doctor. A skill import supplies instructions and resources, not scientific software or a Windows execution connection.

For a clone, enter the Cairystal folder to verify package integrity. Choose the complete [Chinese skill](Cairystal/Chinese/small-molecule-crystal/SKILL.md) or [English skill](Cairystal/English/small-molecule-crystal/SKILL.md). Do not copy SKILL.md alone.

## Use

From the selected skill directory run `python -B cairystal.py version`, `workflow` or `list`. All 70 tools remain available. Chemistry and current diffraction evidence take priority; low R or zero A/B alerts does not establish correctness. Same-job report rendering can be reused only when content and environment match, with full QA. Official reports must match the final CIF.

This release consolidates the cairystal.py entry, authoritative release_info.json version and shared mainline/tool map. Use standard autorun by default or select fast explicitly. All 70 tools and scientific checks remain available; the previous release is retained. Regression counts are not crystal counts or accuracy estimates. WorkBuddy and Feishu end-to-end execution remains unverified. See [validation](Cairystal/VALIDATION.md) and the [distribution review](docs/PUBLIC_REVIEW.md).

## Licence and feedback

Commercial use, modification and redistribution require separate permission, subject to applicable exceptions. Third-party components retain their own rights. See [notices](THIRD_PARTY_NOTICES.md) and [privacy](PRIVACY.md). The project contains AI-assisted code and documentation.

Remove unpublished specimen data and credentials from feedback. Contact: caizhuoerr@qq.com; WeChat crystal-idiot.

## Changes

See [release notes](CHANGELOG.md). Refinement, AB checks and authorized IUCr validation remain required. A converged working model is not a certification of publication readiness. Generate a profile for your own computer.


交付完成后自动同步任务状态；重复续跑不会重新解结构或上传。旧版任务只需使用状态恢复命令，详见 [delivery state recovery](Cairystal/Chinese/small-molecule-crystal/references/delivery-state-sync.md)。

Completed helper delivery now synchronizes the coordinator and page. Repeated resume verifies the existing files without re-solving or re-uploading. The previous release remains available.


本版新增普通小分子的二维结构辅助分流，并包含已测试的局部片段定位和轻原子筛选。原子齐全时优先匹配/指认；缺刚性片段时按锚点和本次密度试修。不是任意二维图片自动生成最终晶体结构。每次更新的日期和内容见 [CHANGELOG](CHANGELOG.md)。

This release routes supplied 2D chemistry for ordinary molecules as well as extended structures, and includes local anchored fragment placement and light-atom triage. Complete scoped models prefer graph/element comparison; incomplete rigid fragments use current anchors/density and native trials. Arbitrary-image-to-final-model automation is not claimed.


2026-12-03 / 0.3.7：新增有界自动无序分支，支持经二维图确认的长链重建、同晶胞高对称筛查和镜面叔丁基候选；本轮镜面例改善，但长链和团簇仍有未解决问题，不能承诺通用无序成功率。完整日期与更新内容见 CHANGELOG。

2026-12-03 / 0.3.7: bounded chain, same-cell symmetry and mirror tBu comparisons are connected to the mainline. One mirror example improved; chain and cluster remain partial. No universal disorder success rate is claimed.


2026-12-04 / 0.3.10-preview

Export completed sealed artifacts directly with one source-hash pass and verified copies; independent destination receipts support repeat exports. No repeated solve, upload, report generation or unchanged-page review. Preserve AB as scientific findings while delivering diagnostic files; integrity/content/layout errors still require correction. Two existing real deliveries took about 0.90–0.94 s before and 0.38–0.39 s after for export only, not total refinement.


2026-12-04 / 0.3.10-preview

Combine element, label and H preparation for a unique complete graph; merge necessary naming with weighting, stop only on documented model stability, deduplicate bounded exception trials while retaining deferred plans, and make the interactive viewer optional. Chemistry checks, official structure-factor validation and bilingual Word remain. Two inputs were independently solved with both versions. Perchlorate time outside official validation decreased from 37.94 to 36.20 s, but official waiting raised total time from 120.56 to 148.63 s; no general end-to-end speedup is claimed. The second input required boundary-contact and convergence intervention; remaining C alerts and limitations are retained.


2026-12-05 / 0.3.10-preview

Official delivery downloads only the checkCIF PDF by default, without waiting for ckf.html. Structure-factor validation, PDF confirmation and A/B parsing, and bilingual Word remain. Add lossless response compression, transport phase timing and complete/partial receipt reuse, without retrying an uncertain POST. Two unchanged existing CIFs were each submitted once, with both download versions sharing the same receipt; retrieval was 47.86→4.39 s for V26 and 272.76→10.68 s for P71. These are report-retrieval times, not complete structure-solution times.
