from pathlib import Path
import tempfile
import unittest

import gemmi
from report_preflight import review_contacts
from cif_format_check import inspect
from iucr_validation import validate


class DensityMethodTests(unittest.TestCase):
    def candidate(self, folder, method, measured="?"):
        path = Path(folder) / "model.cif"
        path.write_text(f"data_model\n_exptl_crystal_density_method '{method}'\n"
                        f"_exptl_crystal_density_meas {measured}\n_exptl_crystal_density_diffrn 0.862\n"
                        "_refine_special_details 'Original note.'\n", "ascii")
        return path

    def test_report_moves_note_once_and_keeps_unknown(self):
        with tempfile.TemporaryDirectory() as d:
            path = self.candidate(d, "host formula only; masked solvent excluded")
            self.assertTrue(inspect(path)["errors"])
            self.assertTrue(review_contacts(path)["density_method_correction"])
            corrected = path.read_bytes()
            b = gemmi.cif.read_file(str(path)).sole_block()
            self.assertEqual(b.find_value("_exptl_crystal_density_method"), "?")
            self.assertEqual(b.find_value("_exptl_crystal_density_meas"), "?")
            self.assertEqual(b.find_value("_exptl_crystal_density_diffrn"), "0.862")
            self.assertIn("Original note.", b.find_value("_refine_special_details"))
            self.assertIn("masked solvent excluded", b.find_value("_refine_special_details"))
            self.assertFalse(inspect(path)["errors"])
            self.assertFalse(review_contacts(path)["density_method_correction"])
            self.assertEqual(path.read_bytes(), corrected)

    def test_real_experimental_observations_remain_intact(self):
        for method, measured in [("flotation", "1.081(3)"), ("flotation; masked solvent excluded", "1.08"), ("not measured", "?")]:
            with self.subTest(method=method), tempfile.TemporaryDirectory() as d:
                path = self.candidate(d, method, measured)
                before = path.read_bytes()
                self.assertFalse(review_contacts(path)["density_method_correction"])
                self.assertEqual(path.read_bytes(), before)

    def test_conflicting_observation_requires_local_review(self):
        with tempfile.TemporaryDirectory() as d:
            path = self.candidate(d, "host-only formula", "1.08")
            before = path.read_bytes()
            with self.assertRaisesRegex(ValueError, "Measured density"):
                review_contacts(path)
            self.assertEqual(path.read_bytes(), before)

    def test_direct_upload_stops_before_network_or_freezing(self):
        with tempfile.TemporaryDirectory() as d:
            path = self.candidate(d, "host formula only; masked solvent excluded")
            out = Path(d) / "official"
            with self.assertRaisesRegex(ValueError, "_exptl_crystal_density_method"):
                validate(path, out, authorized=True)
            self.assertFalse(out.exists())
