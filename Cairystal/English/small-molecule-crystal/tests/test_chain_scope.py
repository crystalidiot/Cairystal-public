from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import gemmi
from chain_scope import geometry, segment


class ChainScopeTests(unittest.TestCase):
    def test_noneligible_riding_frames_skip_cif(self):
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp)
            (p/'case.res').write_text('TITL ring\nCELL .71 10 10 10 90 90 90\nLATT 1\nSFAC C H\nUNIT 2 2\nFVAR 1\nC1 1 .1 .1 .1 11 .04\nAFIX 43\nH1 2 .2 .1 .1 11 -1.2\nAFIX 0\nHKLF 4\nEND\n','ascii')
            self.assertEqual(segment(p),[])

    def test_shared_end_is_counted_in_both_conformers(self):
        keys=['C2','C3'];path=['C1','C2','C3','C4']
        mp={k:{s:k+s for s in 'AB'} for k in keys}
        coords={'C1':{'xyz':[.1,.1,.1]},'C4':{'xyz':[.55,.1,.1]}}
        for k,x in [('C2',.25),('C3',.40)]:
            for s in 'AB':coords[k+s]={'xyz':[x,.1 if s=='A' else .12,.1]}
        rows=geometry(keys,path,coords,gemmi.UnitCell(10,10,10,90,90,90),mp)
        self.assertEqual(len(rows),6)
        self.assertAlmostEqual(rows[0]['length_A'],1.5)
        self.assertEqual(rows[-1]['b'],'C4')

    def test_map_needs_own_native_phases(self):
        from chain_scope import density_grid
        with tempfile.TemporaryDirectory() as t:
            p=Path(t)/'case.fcf';p.write_text('data_case\n_shelx_refln_list_code 4\n')
            with self.assertRaisesRegex(ValueError,'LIST 6'):density_grid(p)
