# Cairystal

[中文](README.md)

Cairystal provides small-molecule crystal solving, refinement, checkCIF and bilingual reporting workflows for assistants with local file and process access, including ChatGPT/Codex, WorkBuddy and agents connected to a Windows execution host. Install scientific programs separately.

<!-- cairystal:release:start -->

**Version: 0.3.10-preview (2026-12-05).**

## Latest update

Official delivery downloads only the checkCIF PDF by default, without waiting for ckf.html. Structure-factor validation, PDF confirmation and A/B parsing, and bilingual Word remain. Add lossless response compression, transport phase timing and complete/partial receipt reuse, without retrying an uncertain POST. Two unchanged existing CIFs were each submitted once, with both download versions sharing the same receipt; retrieval was 47.86→4.39 s for V26 and 272.76→10.68 s for P71. These are report-retrieval times, not complete structure-solution times.

[Complete changelog](CHANGELOG.md)

<!-- cairystal:release:end -->

This public source repository uses [Noncommercial Academic Use License 1.1](LICENSE). It is not a permissive open-source licence. Platform, statutory and third-party exceptions remain applicable.

## Download and setup

- [Complete package](downloads/Cairystal-0.3.10-preview-public-academic.zip) · [Release](https://github.com/crystalidiot/Cairystal-public/releases/tag/v0.3.10-preview)
- [Chinese import ZIP](downloads/Cairystal-zh-CN.skill.zip) · [English import ZIP](downloads/Cairystal-en.skill.zip)
- [Installation](Cairystal/INSTALL.md) · [Handoff](Cairystal/HANDOFF.en.md) · [Host requirements](Cairystal/跨平台使用.md) · [SHA256](downloads/SHA256.json)

Extract the complete package, read INSTALL.md and run `python -B verify_package.py`. Install dependencies, generate a local profile and run doctor. A skill import supplies instructions and resources, not scientific software or a Windows execution connection.

For a clone, enter the Cairystal folder to verify package integrity. Choose the complete [Chinese skill](Cairystal/Chinese/small-molecule-crystal/SKILL.md) or [English skill](Cairystal/English/small-molecule-crystal/SKILL.md). Do not copy SKILL.md alone.

## Use

From the selected skill directory run `python -B cairystal.py version`, `workflow` or `list`. All 70 tools remain available. Chemistry and current diffraction evidence take priority; low R or zero A/B alerts does not establish correctness. Reuse prior QA records for unchanged same-job artifacts instead of repeating generation and inspection. Official reports must match the final CIF.

This release consolidates the cairystal.py entry, authoritative release_info.json version and shared mainline/tool map. Use standard autorun by default or select fast explicitly. All 70 tools and scientific checks remain available; the previous release is retained. Regression counts are not crystal counts or accuracy estimates. WorkBuddy and Feishu end-to-end execution remains unverified. See [validation](Cairystal/VALIDATION.md) and the [distribution review](docs/PUBLIC_REVIEW.md).

## Licence and feedback

Commercial use, modification and redistribution require separate permission, subject to applicable exceptions. Third-party components retain their own rights. See [notices](THIRD_PARTY_NOTICES.md) and [privacy](PRIVACY.md). The project contains AI-assisted code and documentation.

Remove unpublished specimen data and credentials from feedback. Contact: caizhuoerr@qq.com; WeChat crystal-idiot.
