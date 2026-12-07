import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

from extinction_trial import compare, evidence, supported
from sample_metadata import paired_fields, synchronize, verify


class SampleMetadataTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)
        self.hkl = self.root / "data.hkl"
        self.hkl.write_bytes(b"measured")
        self.manifest = self.root / "input.json"
        self.manifest.write_text(json.dumps({"case_id":"X", "hkl_file":"data.hkl"}))
        self.tag = "_cell_measurement_theta_min"
        self.meta = self.root / "experimental_metadata.json"
        self.cif = self.root / "final.cif"
        self.cif.write_text("data_x\n_atom_site_label C1\n")

    def sidecar(self, case="X", value="2.450(5)"):
        self.meta.write_text(json.dumps({"case_id":case,"fields":{
            self.tag:{"value":value,"cif_token":value},"_atom_site_label":{"value":"ignored"}}}))

    def test_round_trip_and_readback(self):
        self.sidecar()
        fields, binding = paired_fields(self.root, self.hkl)
        self.assertEqual(binding["case_id"], "X")
        self.assertEqual(synchronize(self.cif,fields),[self.tag])
        verify(self.cif,fields)
        self.assertIn("2.450(5)",self.cif.read_text())
        self.assertIn("_atom_site_label C1",self.cif.read_text())
        self.assertFalse(synchronize(self.cif,fields))
        self.cif.write_text("data_x\n_atom_site_label C1\n")
        with self.assertRaises(ValueError):verify(self.cif,fields)

    def test_wrong_case_or_reflections(self):
        self.sidecar(case="other")
        with self.assertRaises(ValueError):paired_fields(self.root,self.hkl)
        self.sidecar()
        other=self.root/"another.hkl";other.write_bytes(b"different")
        with self.assertRaises(ValueError):paired_fields(self.root,other)

    def test_numeric_json_keeps_cif_uncertainty(self):
        row={"value":2.45,"cif_token":"2.450(5)"}
        self.meta.write_text(json.dumps({"case_id":"X","fields":{self.tag:row}}))
        fields,_=paired_fields(self.root,self.hkl)
        self.assertEqual(fields[self.tag],"2.450(5)")
        row["cif_token"]="2.46(5)"
        self.meta.write_text(json.dumps({"case_id":"X","fields":{self.tag:row}}))
        with self.assertRaises(ValueError):paired_fields(self.root,self.hkl)

    def test_missing_and_conflict(self):
        self.assertEqual(paired_fields(self.root,self.hkl),({},{}))
        self.sidecar(); fields,_=paired_fields(self.root,self.hkl)
        for old in (".","3.0","2.450(7)"):
            text=f"data_x\n{self.tag} {old}\n"
            self.cif.write_text(text)
            with self.assertRaises(ValueError):synchronize(self.cif,fields)
            self.assertEqual(self.cif.read_text(),text)


class ExtinctionTests(unittest.TestCase):
    def test_coefficient_needs_positive_significance_and_pairing(self):
        for value,ratio,paired,expected in [(0.09,13,True,True),(-0.09,13,True,False),(0.01,1,True,False),(0.09,13,False,False)]:
            self.assertEqual(supported(dict(value=value,absolute_value_over_su=ratio,cif_res_consistent=paired)),expected)

    def test_warning_alone_does_not_launch_shelxl(self):
        with tempfile.TemporaryDirectory() as tmp, patch("extinction_trial.run") as native:
            p=Path(tmp)
            (p/"model.res").write_text("CELL .71073 10 10 10 90 90 90\nHKLF 4\nEND\n")
            (p/"model.lst").write_text("Extinction (EXTI) or solvent water (SWAT) correction may be required")
            self.assertEqual(compare(p,{},p,{})[2]["status"],"skipped_no_intensity_signal")
            native.assert_not_called()

    def test_requires_both_trends(self):
        lst="Fc/Fc(max) 0 1\nK 1 1 .92\nResolution(A) 1 inf\nK 1 1 .89\n** Extinction (EXTI) or solvent water (SWAT) correction may be required **"
        self.assertTrue(evidence(lst))
        self.assertFalse(evidence(lst.replace(".89","1.05")))
