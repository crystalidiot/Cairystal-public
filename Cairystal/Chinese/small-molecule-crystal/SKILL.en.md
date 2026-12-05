---
name: small-molecule-crystal
description: Cairystal small-molecule crystallography toolbox using local SHELX/PLATON for solution, refinement, A/B diagnosis, official IUCr checkCIF and bilingual Word reports; scripts handle routine work and scientific ambiguities go to an agent or specialist.
---

# Cairystal

Use an isolated job directory, preserve inputs and comparisons, and deliver traceable models and reports. [中文](SKILL.zh-CN.md)

**Chemistry and current diffraction evidence first; A/B second.** Zero A/B, low R or convergence alone do not establish correctness. [Chemical evidence](references/chemical-first.en.md)

Within task authorization and available permissions, the toolbox is a convenience, not an exclusive command list. Use native SHELX/PLATON or a task-specific script when a helper does not fit. Keep the current-model evidence and alternatives; no skill modification is required before proceeding. After reviewing a native candidate, `autorun continue-native` returns it to this job without replaying solution or graph matching. See [native continuation](references/adaptive-science.md).

## One entry point

Run `python -B cairystal.py version --json` from this skill directory. Record the actual version and path. `release_info.json` is authoritative; resume existing jobs with their pinned release. See [installation](START.en.md) on a new machine.

```text
python -B cairystal.py workflow
python -B cairystal.py list
python -B cairystal.py describe TOOL --json
python -B cairystal.py run TOOL -- --help
```

Use `autorun` by default. Use `fast` when a quick working model is requested; [fast mode](references/fast-mode.md) bounds trial budgets while retaining chemistry, occupancy, A/B, official validation and report checks.


## Choose the route for the chemistry

An ordinary organic graph is a convenience, not a prerequisite. For cages/clusters, coordination, disorder or unknown chemistry outside a helper's scope, continue current-model/density review, compare native INS candidates with `stage`, and return through `complete` for refinement, official validation and reports. Do not force chemistry into a template or repeatedly ask the customer for a missing graph. `model-strategy` provides applicability hints; see [native modelling and solvent routing](references/adaptive-science.md).

## Mainline

1. **Input and missing facts.** Pin the profile, permitted inputs, new job directory and original HKL hashes. Read paired PCF/cif_od records first. Ask remaining questions together: colour/habit/three dimensions (e.g. green, block, 0.050 × 0.051 × 0.052 mm), and all possible elements including solvents/counterions or an optional 2D drawing. Leave unknown facts unknown; examples are not measurements and element lists are not stoichiometry. [Intake](references/one-time-intake.md)
2. **Solution and identity.** SHELXT → initial screening → element, connectivity and occupancy review. Compare evidence-based SHELXD hypotheses when appropriate. `chemistry-screen` supports bounded current-run elemental contrasts; low R does not automatically establish identity. [Input routing](references/mainline-and-exceptions.md)
3. **Hydrogens and refinement.** Applicable reviewed chemical graph → `hydrogen-continue` → SHELXL/weights → native H count, UNIT, geometry and displacement checks. Identify inferred graphs honestly, separately from independently supplied 2D structures. [Chemistry continuation](references/chemistry-handoff.md)
4. **Local validation and trials.** `route-problem` finds strategies; `ab-auto` executes supported comparisons. Model changes return to refinement/validation. Resolve scientific ambiguities using current density and candidates instead of merely stopping with “needs AI”. [Shared route map](references/flow-handoffs.md)
5. **Official validation and delivery.** Freeze the selected CIF/structure factors and perform authorized IUCr validation. Resume a matching receipt rather than re-solving. Generate both Word reports, run QA and verify four deliverables in the customer's data directory under `Cairystal`. Give that location and remaining issues in the final reply. [Completion/recovery](references/delivery-completion.md)

## Shared decision rules

- Use references within the authorized scope and keep blind-test restrictions. Assess every model against this specimen’s data.
- Continue routine fallback solution, element/H/weight and supported disorder trials in new directories. Reuse supplied facts and authorization. Ask only for essential customer-only facts, changed objectives or missing upload/SQUEEZE authorization; an unknown answer does not block unrelated work.
- Investigate twin indications with bounded `twin-quick` trials before outlier exclusion. Handle 919/934 through the documented fixed-list OMIT acceptance rules; retain originals and records. SQUEEZE retains case-specific consent and contribution accounting. [Automatic A/B branch](references/automatic-ab-mainline.md)
- Execute assistant-owned next steps in `handoff.json`. Preserve partial models when scientific ambiguity remains. Resume network/report failures from their delivery checkpoint without re-solving. Missing final CIF, IUCr PDF or either Word report must be reported as incomplete.

## Tools on demand

`describe` exposes inputs, outputs, dependencies, effects, boundaries and mainline stages. Native exit codes and logs remain intact. Consult the [tool index](references/toolbox.en.md) only when needed.

Resume by expected HKL and selected CIF fingerprint: [case resume](references/case-resume.md). A displayed route is not evidence that an automatic repair has been implemented or executed.

Completed delivery automatically refreshes the parent job; see [state recovery](references/delivery-state-sync.md).

`chemistry-screen` now defers low-priority C/N/O contrasts only when current signed density, ADPs and local geometry agree. Missing evidence retains comparison; this does not certify chemistry. Use `--comparison-policy exhaustive` or `--force-sites` to override. See [light-atom screening](references/light-atom-screening.md).

For a known rigid fragment with missing heavy atoms, `fragment-place` combines independent ideal geometry, current anchors and Q peaks before native trial refinement. This is local placement, not whole-cell global solution. See [fragment placement](references/fragment-placement.md).

For a supplied 2D structure, use [known-structure routing](references/known-structure-routing.md) for ordinary molecules as well as coordination, clusters and MOFs. Prefer graph/element comparison when scoped sites are present; use `fragment-place` for an incomplete rigid fragment with trustworthy anchors. A molecular drawing does not automatically define the asymmetric-unit composition.

Use bounded `disorder-auto` comparisons for reviewed-chain short bonds and supported special-site/mirror tBu hypotheses, then rerun scientific review. Normal chains skip; zero AB is not acceptance. See [disorder mainline](references/disorder-mainline.en.md).

Use [lean delivery](references/lean-delivery.en.md): `run export` reuses sealed files without resolving, uploading or rebuilding reports. Preserve AB as scientific findings rather than file-packaging failures.

Use [continuous execution and bounded trials](references/streamlined-mainline.en.md): combine supported preparation/refinement steps, stop evidenced stable weight iterations, retain deferred alternatives, and generate the optional viewer only when requested. Chemistry checks, official PDF and both Word languages remain.

Follow [official PDF retrieval](references/official-pdf-transfer.en.md): download the official PDF only by default, reuse exact-CIF receipts, and retain structure-factor validation, A/B checks and both Word languages. FCF HTML detail is optional.

Competing ordinary 2D assignments and phasing candidates start with six cycles. Inspect convergence, ADPs and the per-candidate attempt record. Execution errors stay unresolved. A converged assignment with a clearly broken required C/N/O bond can be excluded. Prepare frozen-CIF tables while awaiting the official PDF and use its actual alerts for final reporting.

For numbered RESI or identified solvent, use `resi-solvents` to place a solvent fragment, restore scoped hydrogens, refine and finish. Preserve local names, occupancy and native restraints. See [solvent residues and commands](references/resi-solvents.md).
