import json
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

from sample_metadata import CELL_MEASUREMENT, submission_fields, submission_readback, synchronize


class DirectDeliveryMetadataTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.folder = Path(temp.name)
        self.hkl = self.folder / "data.hkl"
        self.hkl.write_bytes(b"independent reflections")
        self.cif = self.folder / "model.cif"
        self.cif.write_text("data_sample\n_diffrn_reflns_theta_max 30\n", encoding="ascii")

    def test_frozen_direct_delivery_keeps_real_measured_subset(self):
        (self.folder / "input.json").write_text(json.dumps({"case_id":"A","hkl_file":"data.hkl"}))
        values = dict(zip(CELL_MEASUREMENT, ["4022", "2.4549", "26.3922"]))
        metadata = {"case_id":"A","fields":{tag:{"value":v} for tag,v in values.items()}}
        (self.folder / "experimental_metadata.json").write_text(json.dumps(metadata))
        fields, binding = submission_fields(self.cif, self.hkl, self.folder)
        self.assertEqual(binding["case_id"], "A")
        self.assertEqual(set(synchronize(self.cif,fields)), set(values))
        self.assertEqual(submission_readback(self.cif, fields), {"values":values,"unreported":[]})
        self.cif.write_text(self.cif.read_text().replace("26.3922","26.5"))
        with self.assertRaisesRegex(ValueError,"theta_max"):
            submission_readback(self.cif,fields)
        with self.assertRaisesRegex(ValueError,"theta_max"):
            submission_fields(self.cif,self.hkl,self.folder)

    def test_no_experimental_record_or_restricted_input(self):
        with patch("sample_metadata.read_record",side_effect=AssertionError("forbidden read")):
            fields,_=submission_fields(self.cif,self.hkl,None)
        before=self.cif.read_bytes()
        self.assertEqual(synchronize(self.cif,fields), [])
        self.assertEqual(submission_readback(self.cif,fields)["unreported"], list(CELL_MEASUREMENT))
        self.assertEqual(self.cif.read_bytes(),before)

    def test_partial_values_from_two_sources_must_make_a_valid_final_range(self):
        self.cif.write_text("data_sample\n_cell_measurement_theta_min 20\n_cell_measurement_theta_max 10\n")
        with self.assertRaisesRegex(ValueError,"Invalid final cell"):
            submission_readback(self.cif,{})

    def test_pipeline_exports_generated_reports_without_a_word_reviewer(self):
        import crystal_pipeline
        folder=self.folder/"finish"
        delivery=folder/"delivery_run"
        delivery.mkdir(parents=True)
        (folder/"config.json").write_text("{}")
        (folder/"state.json").write_text(json.dumps({"status":"ready_to_package"}))
        receipt={"directory":str(self.folder/"Cairystal")}
        def seal(run,target):
            self.assertEqual((run,target),(delivery,self.folder))
            (delivery/"result.json").write_text(json.dumps({"status":"delivery_complete_needs_scientific_review","customer_delivery":receipt,"customer_notice":"OK","zip":{"path":"reports.zip"}}))
        state={"status":"ready_to_package","finish_root":str(folder),"data_directory":str(self.folder),"events":[]}
        with patch("crystal_delivery.finalize_generated",side_effect=seal) as export, patch("report_autoqa.run",side_effect=AssertionError("Unexpected Word QA")):
            crystal_pipeline.complete_report_qa(self.folder,state,SimpleNamespace())
            crystal_pipeline.complete_report_qa(self.folder,state,SimpleNamespace())
            self.assertEqual(export.call_count,1)
        self.assertEqual(state["status"],"complete")
        self.assertEqual(state["word_review"],"not_performed")
        self.assertEqual(state["delivery"],receipt["directory"])
