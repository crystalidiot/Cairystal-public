"""One fixed-weight EXTI comparison on a reviewed, ordinary HKLF 4 model."""
import contextlib
import io
import re
from types import SimpleNamespace

import gemmi
from crystal_runtime import records, sha
from refinement_controls import analyse
from refinement_gate import assess
from run_crystal_stage import run


def evidence(lst):
    section = lst.rsplit("Analysis of variance for reflections employed in refinement", 1)[-1]
    marker = "Extinction (EXTI) or solvent water (SWAT) correction may be required"
    if marker.casefold() not in section.casefold():
        return {}
    section = section.split("Most Disagreeable Reflections", 1)[0]
    tables = re.findall(r"^\s*(Fc/Fc\(max\)|Resolution\(A\))[^\n]*\n(?:(?!^\s*(?:Fc/Fc\(max\)|Resolution\(A\))).)*?^\s*K[ \t]+([\d. \t]+)$", section, re.M | re.S)
    ratios = {label: float(values.split()[-1]) for label, values in tables if len(values.split()) >= 3}
    return ratios if len(ratios) == 2 and all(0 < k < .98 for k in ratios.values()) else {}


def coefficient(stage):
    block = gemmi.cif.read_file(str(stage / "model.cif")).sole_block()
    return analyse((stage / "model.res").read_text("latin1"), block)["extinction"]


def supported(item):
    return bool(item["cif_res_consistent"] and item["value"] > 0 and (item["absolute_value_over_su"] or 0) >= 3.33)


def compare(current, gate, root, cfg):
    from routine_finish import movement_review, read_weights, weight_ins
    baseline = (current / "model.res").read_text("latin1")
    rows = records(baseline)
    excluded = {"EXTI", "SWAT", "TWIN", "BASF", "ABIN", "BLOC", "SQUE", "OMIT"}
    if (any(r[0].upper() in excluded or (r[0].upper()=="PART" and r[1:] and float(r[1]) != 0) for r in rows)
            or not any(r[0].upper()=="HKLF" and len(r)==2 and r[1]=="4" for r in rows)):
        return current, gate, {"status": "skipped_existing_or_complex_controls"}
    ratios = evidence((current / "model.lst").read_text("latin1"))
    if not ratios:
        return current, gate, {"status": "skipped_no_intensity_signal"}
    # LIST 4 observations include the model-dependent extinction correction.
    # Assemble an uncorrected baseline first, keeping the assembly FCF gate intact.
    from assembled_model import prepare as assemble
    source = current
    try:
        current, assembly = assemble(source, root/"assembly_before_extinction", "model", cfg["shelxl"], cfg.get("timeout",180), None)
    except (ValueError, OSError, RuntimeError) as exc:
        return source, gate, {"status":"retained_baseline","reason":str(exc),"stage":"assembly_before_extinction"}
    if current != source:
        gate = assess(current,"model")
        baseline = (current/"model.res").read_text("latin1")
        ratios = evidence((current/"model.lst").read_text("latin1"))
        if not ratios:
            return current, gate, {"status":"skipped_no_intensity_signal_after_assembly"}
    weights = read_weights(baseline)[0]
    text = weight_ins(baseline, weights, cycles=20)
    anchor = re.search(r"(?im)^WGHT\s", text)
    ins = root / "extinction_trial.ins"
    ins.write_text(text[:anchor.start()] + "EXTI 0.01\n" + text[anchor.start():], "ascii")
    dest = root / "extinction_trial"
    receipt = {"status":"retained_baseline", "baseline":str(current), "candidate":str(dest),
               "last_bin_Fo2_over_Fc2":ratios, "assembly":assembly, "weights":weights, "before":gate["metrics"]}
    args = SimpleNamespace(executable=cfg["shelxl"], ins=str(ins), hkl=str(current / "model.hkl"),
                           fab=None, output=str(dest), stem="model", timeout=cfg.get("timeout",180),
                           reason="Paired EXTI test after the SHELXL intensity and resolution variance warnings.")
    try:
        with contextlib.redirect_stdout(io.StringIO()):
            rc = run(args)
        if rc:
            raise ValueError("SHELXL comparison did not complete")
        g = assess(dest, "model")
        receipt.update(after=g["metrics"], coefficient=coefficient(dest))
        if not supported(receipt["coefficient"]):
            raise ValueError("EXTI is not positive, significant and consistently reported")
        if sha(current/"model.hkl") != sha(dest/"model.hkl") or read_weights((dest/"model.res").read_text("latin1"))[0] != weights:
            raise ValueError("Reflections or weights changed")
        receipt["stability"] = movement_review(current/"model.res",dest/"model.res",gate,g,allow_one_exti=True)
        before, after = gate["metrics"], g["metrics"]
        if before["R1_observed"]-after["R1_observed"] < .001 or before["wR2"]-after["wR2"] < .002:
            raise ValueError("Small or inconsistent R1/wR2 change")
        baseline_block = gemmi.cif.read_file(str(current/"model.cif")).sole_block()
        trial_block = gemmi.cif.read_file(str(dest/"model.cif")).sole_block()
        for tag in ("_refine_diff_density_max", "_refine_diff_density_min"):
            if not abs(gemmi.cif.as_number(trial_block.find_value(tag))) <= abs(gemmi.cif.as_number(baseline_block.find_value(tag))) + .05:
                raise ValueError("Residual density worsened or is unavailable")
        receipt["status"] = "selected_empirical_correction"
        return dest, g, receipt
    except (ValueError, RuntimeError, OSError) as exc:
        receipt["reason"] = str(exc)
        return current, gate, receipt
