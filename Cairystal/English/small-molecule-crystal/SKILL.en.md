---
name: small-molecule-crystal
description: Solve and refine small-molecule single-crystal structures with local SHELX and PLATON, investigate alerts, and deliver a final CIF, official IUCr checkCIF PDF and bilingual Word tables.
---

# Cairystal

Prioritize chemical plausibility and the current diffraction evidence, then address A/B alerts. Compare connectivity, occupancies, displacement parameters, residual density and convergence. Use only authorized inputs in blind runs. [Chemical evidence](references/chemical-first.en.md) · [中文](SKILL.zh-CN.md)

## Start

Run `python -B cairystal.py version --json` in the skill directory and record the release and path. On a new machine, [install the software and create a local profile](START.en.md). Start in a fresh job directory and preserve the measured HKL and its hash. Resume an existing job with its pinned release.

## Mainline

With the configuration produced at intake, run `python -B cairystal.py run autorun -- run --config JOB.json --output NEW_RUN`.

1. **Read the specimen information.** Recover experimental metadata from paired PCF, cif_od or other records. Ask once for any missing facts in two groups: (1) colour, habit and three dimensions, e.g. “green, block, 0.050 × 0.051 × 0.052 mm”; (2) all possible elements, including solvent and counterions, with an optional drawing. Record unknowns as such. An element list specifies types only. [Intake](references/one-time-intake.md)
2. **Solve and assign.** Start with SHELXT and check elements, connectivity and occupancy. If there is no usable solution, check input and runtime errors before trying an evidence-based SHELXD search. Match an available drawing to the fresh model and record the provenance of any inferred graph. [Solution routing](references/mainline-and-exceptions.md) · [Known fragments](references/known-structure-routing.md) A user-supplied SMILES from intake flows into the main workflow. A job can also specify `smiles` or `smiles_file`. RDKit converts the expected connectivity, charges and hydrogen counts for matching against the fresh model.
3. **Place hydrogens and refine.** Use reviewed valence, protonation and local geometry. Run SHELXL and check weights, H count, UNIT, displacement parameters and the final maximum absolute shift/esd. Keep the baseline and candidate trials. [Chemistry and hydrogen continuation](references/chemistry-handoff.md) Check systematic absences when assigning the space group. For a complete model with a SHELXL warning and depressed strongest and lowest-angle intensity bins, compare a single empirical EXTI correction at fixed weights and with identical reflections.
4. **Assemble and validate locally.** Assemble before delivery. When independent sites move, regenerate RES/CIF/FCF on a working copy, check occupancies, PART and measured reflections, and reopen the final RES and CIF. Check numerical convergence separately from assembled coordinates. Run PLATON. Use `route-problem` for structural A/B causes and `ab-auto` for supported comparisons. Refine and validate again after a model change. [Branches and return points](references/flow-handoffs.md)
5. **Validate online and deliver.** Freeze the final CIF with structure factors. Submit to IUCr checkCIF with specimen-specific authorization or resume an existing receipt bound to that exact CIF. Check A/B alerts in the official PDF, generate both Word reports from the same frozen CIF and deliver them directly. Skip Word rendering, layout checks and page review. Place the final CIF, official PDF, Chinese Word and English Word in the data directory’s `Cairystal` subfolder. Report the actual path, unresolved findings and missing files. [Delivery and recovery](references/delivery-completion.md) Before freezing, match the sample input.json, raw HKL and experimental_metadata.json and check their reported experimental scalars. Set `use_sample_metadata: false` for tests restricted to other inputs. The Word body contains only numbered captions and editable tables for crystal data and refinement, fractional coordinates and occupancies, anisotropic displacement parameters, bonds, angles, and available hydrogen bonds and symmetry operations. Preserve reported H geometry and uncertainties. Regenerate tables alone with `python -B cairystal.py run report-tables -- --cif FINAL.cif --output NEW_FOLDER`.

## When a step needs attention

Read the current `handoff.json` or `decision_packet.json` and carry out agent-owned steps. Inspect individual tools with `python -B cairystal.py describe TOOL --json`. When a helper cannot represent the chemistry, use native SHELX/PLATON to compare hypotheses against the current density. Rejoin the existing job with `autorun continue-native` after review. Preserve partial models and identify unresolved sites when evidence runs out. [Tools and commands](references/toolbox.en.md) · [Native continuation](references/adaptive-science.md)

Investigate twin indications before a fixed-list 919/934 OMIT trial and retain the all-data control. Obtain specimen-specific consent for SQUEEZE and report its solvent contribution. Reuse existing facts and authorization. Resume network or file-generation failures at the delivery checkpoint. [A/B handling](references/automatic-ab-mainline.md)
