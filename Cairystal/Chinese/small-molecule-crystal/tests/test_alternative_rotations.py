import hashlib
import itertools
import random
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import gemmi
from alternative_rotations import evidence
from audit_occupancy import audit


class MeasuredAlternatives(unittest.TestCase):
    def input(self,path,symmetric):
        rng=random.Random(27)
        with path.open('w') as st:
            for h,k,l in itertools.product((-3,-2,-1,1,2,3),repeat=3):
                value=41+13*(h*h+l*l)+7*k*k if symmetric else rng.randint(20,750)
                st.write(f'{h:4d}{k:4d}{l:4d}{value:8.2f}{1:8.2f}\n')
            st.write('   0   0   0    0.00    0.00\n')
        return {'metadata':{'cell':[8,11,8,90,106,90],'bravais':'Monoclinic(b-unique) P'},
                'inputs':{'hkl':{'path':str(path),'sha256':hashlib.sha256(path.read_bytes()).hexdigest()}}}

    def test_extra_symmetry_requires_measured_support(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)/'data.hkl'
            yes=evidence(self.input(p,True))
            self.assertEqual(yes['status'],'review_extra_rotations')
            self.assertTrue(any(op['pairs']>=30 and op['pairs_over_3sigma']==0 for op in yes['operations']))
            inp=self.input(p,False)
            self.assertEqual(evidence(inp)['status'],'no_supported_extra_rotation')
            inp['inputs']['hkl']['sha256']='changed'
            self.assertEqual(evidence(inp)['status'],'input_changed')

    def test_unremarkable_metric_skips_intensity_read(self):
        with patch('alternative_rotations.read_general',side_effect=AssertionError):
            self.assertIsNone(evidence({'metadata':{'cell':[7,12,18,90,104,90],'bravais':'Monoclinic(b-unique) P'}}))
            self.assertIsNone(evidence({'metadata':{}}))

    def test_negative_part_requires_site_stabilizer(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)/'model.ins'
            p.write_text('TITL demo\nCELL .71 11 13 17 90 90 90\nLATT 1\nSFAC Cu\nUNIT 2\nFVAR .8\nPART -1\nCu1 1 0 0 0 10.5 .03\nCu2 1 .12 .23 .31 10.5 .03\nHKLF 4\nEND\n')
            atoms=audit(p,gemmi)['atoms']
            self.assertTrue(atoms[0]['negative_part_special_site'])
            self.assertNotIn('negative_part_special_site',atoms[1])
