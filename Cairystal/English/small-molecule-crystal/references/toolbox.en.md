# Choose a tool by the problem

Run commands from the Cairystal skill directory. Replace uppercase placeholders with local paths and quote paths with spaces. The registered tools are in `assets/toolbox.json`; consult native help for arguments.

## Start a job

```text
python -B cairystal.py run doctor -- --profile PROFILE.json
python -B cairystal.py run intake-form -- --language en --output NEW_FORM
python -B cairystal.py run intake-accept -- --input ANSWERS.json --profile PROFILE.json --output NEW_INTAKE
python -B cairystal.py run autorun -- run --config NEW_INTAKE/autorun_config.json --output NEW_RUN
```

Prefill known facts from the same specimen. For native inputs outside HKL/P4P initialization, follow [input routing](mainline-and-exceptions.md) using `inspect`, `setup` or `stage`. In blind runs, pass only permitted `--source` files to `project-metadata`. [Intake and provenance](one-time-intake.md)

## Choose a branch

| Observation | Tool and evidence |
|---|---|
| SHELXT has no usable candidate | Check input and environment, then use `solve-cascade` for justified SHELXD hypotheses. [Solution and trial refinement](five-tool-enhancements.md) |
| Uncertain light atoms or a drawing that does not fit | `initial-review` and `chemistry-screen` check geometry, ADPs and density. Use `fragment-place` for a missing rigid fragment with credible anchors. [Light-atom screening and overrides](light-atom-screening.md) · [Placement](fragment-placement.md) |
| Hydrogen, solvent or occupancy assignment | `hydrogen-continue` accepts reviewed graphs, `water-h-trials` compares water orientations, and `resi-solvents` preserves residue-local names for identified solvents. [Hydrogens](chemistry-handoff.md) · [Solvent RESI](resi-solvents.md) |
| Chain, mirror or special-position disorder | Use `disorder-auto` for bounded trials and `fragment-orbits` for symmetry mates, shared sites and occupancy. [Disorder](disorder-mainline.en.md) · [Complete configurations](complete-configurations.en.md) |
| Structural A/B alerts, outliers or a twin indication | `route-problem`, `repair-plan` and `ab-auto` support controlled comparisons by cause. Use `twin-quick` for indicated twins before outlier exclusion. [Alert tools](problem-tool-library.en.md) · [OMIT trials](automatic-ab-mainline.md) · [Twinning](quick-twin.md) |
| Unsupported cage, cluster, coordination or guest | Use `model-strategy`, native `stage`, then `complete` or `autorun continue-native`. For diffuse solvent, retain specimen-specific SQUEEZE consent, the unmasked control and the scattering contribution. [Native modelling](adaptive-science.md) · [SQUEEZE](squeeze-workflow.md) |
| Website or Word failure, or export only | Match `--expected-hkl` and the selected CIF digest. Use `resume-delivery` at the checkpoint, retrieve the official PDF from a matching receipt, or use `export` for sealed files. [Case resume](case-resume.md) · [Official PDF](official-pdf-transfer.en.md) · [Export](lean-delivery.en.md) · [Parent status](delivery-state-sync.md) |

## Commands and further reading

```text
python -B cairystal.py workflow
python -B cairystal.py list --group validation
python -B cairystal.py describe complete --json
python -B cairystal.py run complete -- --help
```

`plan TOOL -- ...` previews the argument vector. `run TOOL -- ...` executes and returns the underlying exit code. Use current job logs to establish what ran. `support` stores feedback locally.

[Operating details](operating-protocol.en.md) · [Combined refinement and trial budgets](streamlined-mainline.en.md) · [Density screening](density-disorder-screening.en.md) · [Disorder and PART](disorder-occupancy.md) · [Symmetry configurations](symmetry-configurations.en.md) · [Method sources](learning-method-map.md) · [Material-derived tools](material-derived-tools.md) · [Native resources](native-performance.md) · [Timing diagnostics](speed-diagnostics.md) · [Full workflow](workflow.md) · [Delivery checkpoints](workflow-reliability.md) · [Local comparisons](evidence-repair-tools.en.md) · [Automatic branches](unified-mainline.md)
