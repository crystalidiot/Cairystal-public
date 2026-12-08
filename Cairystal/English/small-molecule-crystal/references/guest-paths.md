# Tracing a guest from a partial model

The local disorder step detects hydrogenated alkane half-chains with anomalous geometry and ADPs forming an isolated 4–10 carbon molecule by inversion. It compares two internally centrosymmetric conformers with a whole molecule at half occupancy and its inversion mate. The entire molecule can also be traced in a guest-omit difference Fourier.

For a known guest with an observed head, test a saturated continuation by following connected positive density in the peak list and residual Fourier. A supplied phytyl acetate identity and the observed ester/alkene head can identify eligible starting carbons. For another known topology provide observed endpoint labels in the current model and the evidence for the next saturated steps. Stop before a branch or unsaturation. Each comparison explores at most three new carbon sites. Only specify a terminal methyl if supported by the supplied chemistry.

```json
{"guest_chain":{"basis":"The supplied 2D structure shows two saturated steps beyond C7, ending at a methyl.", "endpoints":["C7"], "next_saturated_carbons":2, "terminal_methyl_at_step":2}}
```

Put these fields in the job configuration or original cell input JSON. To compare independently, supply a fresh output directory and a matched case.ins, res, cif, lst, fcf and hkl bundle.

For ordered full-occupancy additions with matching UNIT and a stable unrestrained fit, the routine also refines the new sites anisotropically. It lists the anisotropic model for review if displacement tensors are positive definite, site moves are within 0.10 Å, geometry remains plausible, and no local A/B alert code increases in count.

```text
python cairystal.py run density-disorder -- guest-paths --baseline PAIRED_DIR --output NEW_DIR --profile PROFILE --input-json INPUT_JSON
```

Review the control, individual SHELXL trials, local PLATON records, and result.json. The routine releases newly introduced distance restraints and checks geometry, occupancies, displacement parameters, clashes and convergence. Solutions that reach the same sites are grouped. Restraint-dependent models are listed separately. An unsupported trace leaves the starting model intact. Final composition, factor pairing, and full scientific review remain part of delivery.
