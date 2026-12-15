---
name: small-molecule-crystal
description: Solve and refine small-molecule single-crystal structures with local SHELX and PLATON, investigate alerts, and deliver a final CIF, official IUCr checkCIF PDF and bilingual Word tables.
---

# Cairystal

Prioritize chemistry and the current diffraction evidence, then address A/B alerts. Respect the allowed inputs in blind runs. [中文](SKILL.zh-CN.md)

## Run

On a new machine, [install the programs and create a machine profile](START.en.md). From the skill directory record the release and path. Start each new job in a separate directory with its intake configuration. Resume jobs with their pinned release.

```text
python -B cairystal.py version --json
python -B cairystal.py run autorun -- run --config JOB.json --output NEW_RUN --brief next
```

| Stage | Action |
|---|---|
| Intake | Match HKL, cell, wavelength and experimental records such as PCF or cif_od. Ask once for remaining facts in two groups. Request possible elements including solvent/counterions and an optional drawing or SMILES. Request colour, habit and dimensions, e.g. “green, block, 0.050 × 0.051 × 0.052 mm”. Elements specify types only. Preserve the measured HKL and its hash. [Intake](references/one-time-intake.md) |
| Solve | HKLF 4 plus cell and wavelength in JSON can start SHELXT. Check extinctions, symmetry and density. Investigate input and software errors before trying a chemically supported SHELXD search. [Solution routing](references/mainline-and-exceptions.md) |
| Assign the host | Match an available drawing to the current sites. Compare corresponding elements and bonds across repeated hosts before fitting guests. Probe competing C/N assignments from the same model. When all fit poorly, investigate their common misfit. Select using chemistry and diffraction evidence. [2D information](references/known-structure-routing.md) · [Competing models](references/competing-models.md) |
| Add H and refine | Use supported valence, protonation and local geometry. Unknown collection temperature permits idealized X–H geometry and stays unknown in the CIF. Use SHELXL to check weights, occupancy, H counts, UNIT, ADPs, difference density and convergence. [Hydrogen treatment](references/chemistry-handoff.md) |
| Assemble and validate | Check the assembled coordinates and paired RES/CIF/FCF. Run PLATON. Use `route-problem` to diagnose structural alerts and `ab-auto` for supported comparisons. Refine and validate changed models. [A/B tools](references/automatic-ab-mainline.md) |
| Deliver | Check same-specimen metadata, freeze the CIF with structure factors, then submit to IUCr with specimen-specific authorization or recover the PDF using the receipt for this exact CIF. Check official A/B alerts. Generate Chinese and English Word tables from this CIF. Give the four file paths in the input directory’s `Cairystal` folder and explain missing items or unresolved findings. [Delivery and recovery](references/delivery-completion.md) |

## When a stage needs attention

Read `fragment_check` for [component and protonation comparisons](references/fragment-controls.md). Disclose `pending_review` for [symmetry](references/symmetry-trials.md), charge assumptions or missing data with local drafts. Resolve those before formal delivery. For paths, read `NEW_RUN/result.json` or use `status --run NEW_RUN --brief` without another solve.

When `absence_check` is present, consult the [absence follow-up](references/symmetry-trials.md) and `pipeline/first_model_trial/matched_settings/reflections.csv`. Distinguish unstable controls from persistent discrepancies. Do not switch settings or omit rows automatically.

Without a graph, start with `next`, `issues` and `note` in the brief. Resolve relative paths from the run directory. Do not replay completed trials. For a local modelling job, `working_model_ready` means a provisional CIF and draft tables are available. Disclose pending warnings. For unresolved questions consult only the relevant sites or reflections in the [provisional comparison](references/riding-evidence.md). Verify symmetry, elements, charge and protonation before final delivery.

For `review_chain_split`, read `split_check` and the [paired chain trials](references/chain-axis-trials.md). Check bond orders, unresolved H sites and populations in both parts. Both CIFs are provisional. Do not replay trials or deliver them.

For `review_hypotheses`, open the [comparison](references/hypothesis-trials.md) and the control and assembled candidates. Check chemical connectivity, split populations, residuals and overlap assumptions before adoption.

For `review_graph_trials`, open the linked `assignment_review.json`. Compare assignments and H counts by original site label across trials. For a single trial, inspect the largest shift, ADPs and residual density. Check any suggested split against local evidence.

Consult the relevant fields of `handoff.json` only if the brief is insufficient. Use `python -B cairystal.py describe TOOL --json` for an interface. If a graph is unavailable or templates cannot represent the chemistry, compare native models against the current evidence and rejoin with `autorun continue-native` after review.

- **Disorder and guests.** Distinguish local host residuals from diffuse pore density. Model recognizable solvent explicitly. Obtain specimen-specific consent for SQUEEZE and report the solvent contribution. [Density routes](references/residual-route.md) · [Special sites and whole-molecule disorder](references/orientation-guidance.en.md)
- **Outliers and suspected twins.** Check competing intensity explanations before a fixed-list OMIT comparison. Keep the all-data control. Hydrogen-only changes can reuse an eligible same-job twin search. A timeout stays inconclusive. [Tool index](references/toolbox.en.md)
- **Interrupted delivery.** Continue from the frozen CIF or its receipt. For table-only regeneration use `report-tables`. Identify unresolved sites explicitly. [Workflow diagram and code map](references/flow-handoffs.md)
