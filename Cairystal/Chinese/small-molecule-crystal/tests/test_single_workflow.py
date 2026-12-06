import tempfile
import unittest
from pathlib import Path
from execution_mode import options
from scientific_report_rules import basic_findings


class SingleWorkflowTests(unittest.TestCase):
    def test_explicit_standard_and_default_have_identical_options(self):
        cfg={'max_candidates':6,'max_weight_updates':4,'authorize_iucr_upload':False}
        self.assertEqual(options(cfg),dict(cfg,execution_mode='standard'))
        self.assertEqual(options(cfg),options(dict(cfg,execution_mode='standard')))

    def test_removed_mode_requires_original_release(self):
        for value in ('fast',None,'quick'):
            with self.subTest(value=value),self.assertRaises(ValueError):
                options({'execution_mode':value})

class TwinWeightStabilityTests(unittest.TestCase):
    def text(self,fraction):
        return ('TITL fixture\nCELL .71073 10 11 12 90 90 90\nLATT 1\nSFAC C\nUNIT 2\n'
                'WGHT .05\nFVAR 1\nBASF '+str(fraction)+'\nTWIN -1 0 0 0 -1 0 0 0 1\n'
                'C1 1 .1 .2 .3 11 .025\nHKLF 4\nEND\n')

    def test_refined_BASF_value_does_not_change_parameterization(self):
        from routine_finish import model_signature
        self.assertEqual(model_signature(self.text(.30005)),model_signature(self.text(.2999)))
        self.assertNotEqual(model_signature(self.text(.3)),model_signature(self.text('0.2 0.1')))

    def test_bad_or_large_BASF_change_is_still_rejected(self):
        from routine_finish import movement_review
        with tempfile.TemporaryDirectory() as td:
            p=Path(td);(p/'before.res').write_text(self.text(.3))
            for value in [.5,-.1,1.1,float('nan')]:
                (p/'after.res').write_text(self.text(value))
                with self.subTest(value=value),self.assertRaises(ValueError):
                    movement_review(p/'before.res',p/'after.res',{}, {})

if __name__=='__main__':unittest.main()
