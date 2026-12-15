# Cairystal

[中文](README.md)

Cairystal provides small-molecule crystal solving, refinement, checkCIF and bilingual reporting workflows for assistants with local file and process access, including ChatGPT/Codex, WorkBuddy and agents connected to a Windows execution host. Install scientific programs separately.

<!-- cairystal:release:start -->

**Version: 0.3.18-preview (2026-12-15).**

## Latest update

When a molecular graph is unavailable, test H placement and review elements and fragments using connectivity and residual peaks. The new symmetry-screen tool checks systematic absences. For eligible carbon chains, compare split positions and extents against a single-site control and flag bonds and H sites for review.

[Complete changelog](CHANGELOG.md)

<!-- cairystal:release:end -->

[See all changes and verification from 0.3.17 to 0.3.18](docs/releases/0.3.18-preview.md)

This public source repository uses [Noncommercial Academic Use License 1.1](LICENSE). It is not a permissive open-source licence. Platform, statutory and third-party exceptions remain applicable.

## Download and setup

- [Complete package](downloads/Cairystal-0.3.18-preview-public-academic.zip) · [Release](https://github.com/crystalidiot/Cairystal-public/releases/tag/v0.3.18-preview)
- [Chinese import ZIP](downloads/Cairystal-zh-CN.skill.zip) · [English import ZIP](downloads/Cairystal-en.skill.zip)
- [Installation](Cairystal/INSTALL.md) · [Handoff](Cairystal/HANDOFF.en.md) · [Host requirements](Cairystal/跨平台使用.md) · [SHA256](downloads/SHA256.json)

Extract the complete package, read INSTALL.md and run `python -B verify_package.py`. Install dependencies, generate a local profile and run doctor. A skill import supplies instructions and resources, not scientific software or a Windows execution connection.

For a clone, enter the Cairystal folder to verify package integrity. Choose the complete [Chinese skill](Cairystal/Chinese/small-molecule-crystal/SKILL.md) or [English skill](Cairystal/English/small-molecule-crystal/SKILL.md). Do not copy SKILL.md alone.

## Use

From the selected skill directory run `python -B cairystal.py version`, `workflow` or `list`. All 72 tools remain available. Chemistry and current diffraction evidence take priority; low R or zero A/B alerts does not establish correctness. Reuse prior QA records for unchanged same-job artifacts instead of repeating generation and inspection. Official reports must match the final CIF.

Use `autorun` for new jobs. Resume existing jobs with their pinned version. Without a molecular graph, consult the [H and element trials](Cairystal/English/small-molecule-crystal/references/riding-evidence.md). To inspect a space group separately, see the [symmetry-screen example](Cairystal/English/small-molecule-crystal/references/symmetry-trials.md). If the workflow returns `review_chain_split`, check H assignments, bond orders and occupancies in the [paired chain trials](Cairystal/English/small-molecule-crystal/references/chain-axis-trials.md).

WorkBuddy and Feishu end-to-end execution remains unverified. See [validation](Cairystal/VALIDATION.md) and the [distribution review](docs/PUBLIC_REVIEW.md).

## Licence and feedback

Commercial use, modification and redistribution require separate permission, subject to applicable exceptions. Third-party components retain their own rights. See [notices](THIRD_PARTY_NOTICES.md) and [privacy](PRIVACY.md). The project contains AI-assisted code and documentation.

Remove unpublished specimen data and credentials from feedback. Contact: caizhuoerr@qq.com; WeChat crystal-idiot.
