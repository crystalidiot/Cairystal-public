"""Read measured scalars from a paired single-sample export before freezing its CIF."""
import json
import hashlib
import math
from pathlib import Path

import gemmi
from crystal_runtime import sha
from experiment_metadata_state import validate
from pipeline_intake import unlinked
from prepare_validation_metadata import TAGS, available, equivalent, missing, snapshot

CELL_MEASUREMENT = ("_cell_measurement_reflns_used", "_cell_measurement_theta_min", "_cell_measurement_theta_max")


def cell_measurements(cif):
    block = gemmi.cif.read_file(str(cif)).sole_block()
    return {tag: value for tag in CELL_MEASUREMENT if available(value := block.find_value(tag))}


def submission_fields(source_cif, hkl, sample_directory):
    """Preserve known cell observations across reassembly and direct delivery."""
    supplied, binding = paired_fields(sample_directory, hkl)
    fields = {tag: supplied[tag] for tag in CELL_MEASUREMENT if tag in supplied}
    for tag, value in cell_measurements(source_cif).items():
        if tag in fields and not agrees(value, fields[tag]):
            raise ValueError(f"Conflicting cell measurement {tag}: input CIF {value}, sample record {fields[tag]}")
        fields.setdefault(tag, value)
    return fields, binding


def submission_readback(cif, expected):
    verify(cif, expected)
    values = cell_measurements(cif)
    errors = validate(values)
    if errors:
        raise ValueError("Invalid final cell measurements: " + str(errors))
    return {"values": values, "unreported": [tag for tag in CELL_MEASUREMENT if tag not in values]}


def read_record(path):
    path = unlinked(path)
    if path.stat().st_size > 4_000_000:
        raise ValueError("Unexpectedly large sample metadata record")
    data = path.read_bytes()
    return json.loads(data.decode("utf-8-sig")), hashlib.sha256(data).hexdigest()


def paired_fields(directory, hkl):
    if not directory:
        return {}, {}
    directory = unlinked(directory)
    manifest, source = directory / "input.json", directory / "experimental_metadata.json"
    if not (manifest.is_file() and source.is_file()):
        return {}, {}
    meta, mh = read_record(manifest)
    # Other project formats may use the same filenames. Only bind the documented pair.
    name = meta.get("hkl_file") or meta.get("reflections", {}).get("file")
    if not name or not meta.get("case_id"):
        return {}, {"status": "unrecognised_sample_manifest"}
    if not isinstance(name, str) or Path(name).name != name or Path(name).suffix.lower() != ".hkl":
        raise ValueError("Invalid HKL basename in sample metadata manifest")
    original = unlinked(directory / name)
    digest = sha(original)
    if digest != sha(hkl) or meta.get("reflections", {}).get("sha256", digest) != digest or meta.get("hkl_sha256", digest) != digest:
        raise ValueError("Sample metadata does not match the refined HKL")
    data, sh = read_record(source)
    if data.get("case_id") != meta["case_id"] or data.get("hkl_sha256", digest) != digest:
        raise ValueError("Sample metadata has a different case or reflection fingerprint")
    allowed = {k.lower(): k for k in TAGS}
    fields = {}
    for k, row in data["fields"].items():
        tag = allowed.get(k.lower())
        if tag is None:
            continue
        if tag in fields or not isinstance(row, dict) or "value" not in row:
            raise ValueError("Invalid or duplicated sample field: " + k)
        value = row["value"]
        if value in (None, "", "?", "."):
            continue
        if not isinstance(value, (str, float, int)) or isinstance(value, bool):
            raise ValueError("Expected experimental scalar: " + k)
        token = gemmi.cif.quote(str(value))
        if "cif_token" in row and row["cif_token"] != token:
            # A quoted scalar can have multiple equivalent CIF serializations.
            raw = row["cif_token"]
            parsed = gemmi.cif.read_string("data_exp\n" + tag + "\n" + raw + "\n")
            block = parsed.sole_block()
            if len(list(block)) != 1 or block.find_value(tag) != raw:
                raise ValueError("Sample CIF token and value disagree: " + k)
            if gemmi.cif.as_string(raw) != str(value):
                # JSON sometimes stores a nominal number separately from the
                # original CIF token containing its precision and uncertainty.
                if "(" in str(value) or gemmi.cif.as_number(raw) != gemmi.cif.as_number(token):
                    raise ValueError("Sample CIF token and value disagree: " + k)
            token = raw
        fields[tag] = token
    errors = validate(fields)
    if errors:
        raise ValueError("Invalid experimental metadata: " + str(errors))
    return fields, {"case_id": meta["case_id"], "input": str(manifest), "input_sha256": mh,
                    "source": str(source), "source_sha256": sh, "hkl_sha256": digest}


def agrees(old, new):
    if not available(old):
        return False
    if equivalent(old, new):
        return True
    # Serialization may change decimal zeros. Preserve independently supplied s.u.s.
    a, b = gemmi.cif.as_number(old), gemmi.cif.as_number(new)
    return a == b and not ("(" in old and "(" in new and old != new)


def initial_temperature(metadata, specimen, directory, hkl):
    """Resolve observed diffraction temperature before native X-H geometry is generated."""
    tag = "_diffrn_ambient_temperature"
    form = specimen.get("cif_fields", {}).get(tag)
    fields, binding = paired_fields(directory, hkl) if directory else ({}, {})
    token = fields.get(tag)
    if token is None and form is None:
        return
    if form is not None and token is not None and not agrees(str(form), token):
        raise ValueError(f"Conflicting measured diffraction temperatures: specimen {form}, sample {token}")
    original = token if token is not None else str(form)
    if form is not None and "(" in str(form) and "(" not in original:
        original = str(form)
    kelvin = gemmi.cif.as_number(original)
    if not math.isfinite(kelvin) or kelvin <= 0:
        raise ValueError("Invalid measured diffraction temperature in K: " + original)
    if "temperature_K" in metadata and abs(kelvin - metadata["temperature_K"]) > .51:
        raise ValueError("User/P4P temperature conflict or conflicting paired diffraction temperature")
    metadata["temperature_K"] = kelvin
    metadata["temperature_token"] = original
    if token is not None:
        metadata["diffraction_temperature_source"] = dict(binding, tag=tag, cif_token=token)


def synchronize(cif, fields):
    if not fields:
        return []
    doc = gemmi.cif.read_file(str(cif))
    block = doc.sole_block()
    before = snapshot(doc)
    filled = []
    for tag, token in fields.items():
        old = block.find_value(tag)
        if old != "." and (missing(old) or (agrees(old, token) and "(" in token and "(" not in old)):
            block.set_pair(tag, token)
            before[block.name][tag.lower()] = ("scalar", token)
            filled.append(tag)
        elif not agrees(old, token):
            raise ValueError(f"Review conflicting experimental field {tag}: CIF {old}, source {token}")
    if filled:
        if snapshot(doc) != before:
            raise ValueError("Unexpected CIF edit while merging sample observations")
        doc.write_file(str(cif))
    return filled


def verify(cif, fields):
    if fields:
        block = gemmi.cif.read_file(str(cif)).sole_block()
        for tag, token in fields.items():
            if not agrees(block.find_value(tag), token):
                raise ValueError("Final CIF lost a supplied experimental observation: " + tag)
