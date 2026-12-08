# Whole-molecule orientation disorder

Consider an alternate orientation when an assembled single-molecule solution leaves positive density on distant parts of the skeleton. Compare it with incorrect typing, local torsional disorder and space-group alternatives. Keep the unsplit control and measured intensities.

Autorun screens hydrogen-free single general-position C/N/O molecules before its missing-graph handoff. The screen requires 8–60 heavy atoms, initial R1 of at least 0.09 and separated residual density near at least four sites. These cutoffs route computation. A supplied chemical graph continues through the usual matching path. To run directly:

```text
python cairystal.py run density-disorder -- whole-molecule --baseline CURRENT_STAGE --stem model --output NEW_DIRECTORY --profile PROFILE.json
```

Up to five placements are seeded by spatially distributed difference peaks. Corresponding bonds and 1,3 distances guide the initial two-PART refinements with complementary populations. Supported neutral conjugated motifs receive bounded alternative element and riding-H assignments in both parts. Independent starting placements that converge to similar coordinates trigger matched-weight tests with original, relaxed and released geometry restraints. Review bond distortions, tensors and residual density. Use local fragment tools for localized density. Special-position molecules require separate symmetry, multiplicity and occupancy accounting.

Corresponding same-element sites within 0.40 Å with complementary populations and no attached riding H can be tested as common atoms. Preserve separate and shared models, check the chemical roles in both orientations and compare each branch. The shared-site tool expects a same-run atom correspondence and case.* model files.

```text
python cairystal.py run density-disorder -- whole-shared --baseline MODEL_DIRECTORY --mapping geometry_map.json --output NEW_DIRECTORY --profile PROFILE.json
```

Inspect result.json and native files for each comparison. A candidate still needs chemistry, space group and intensity review before the usual final validation and bilingual delivery.

