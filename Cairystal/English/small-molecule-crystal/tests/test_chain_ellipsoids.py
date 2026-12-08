import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

from chain_ellipsoids import find_sites
from density_disorder import screen_decisions
from compare_diagnostic_trials import changes


def screen(name,n,r,npd=0):
    return dict(name=name,status='screen_complete',metrics={'R1_observed':r,'NPD_atoms':npd},
                plan={'common_disorder':{'atoms':list(range(n)),'chain_seed':{'basis':'ADP'}}})


class ChainTrialTests(unittest.TestCase):
    def test_934_count_change_preserves_occurrence_and_severity(self):
        alert=lambda n,g:dict(code='934',level=g,type=3,text=f'Number of (Iobs-Icalc)/Sigma(W) > 10 Outliers ..   {n} Check')
        change=changes([alert(19,'A')],[alert(17,'A')])
        self.assertFalse(change['added'])
        self.assertEqual(change['value_changed'][0]['before'],alert(19,'A'))
        self.assertEqual(changes([alert(19,'A')],[alert(4,'B')])['added'],[alert(4,'B')])
    def test_close_short_scores_keep_shared_carbons(self):
        short=screen('partial',3,.074); long=screen('long',6,.0735)
        self.assertEqual(screen_decisions([long,short],1)[0][0]['name'],'partial')

    def test_parsimony_does_not_override_bad_adp_or_large_difference(self):
        best=screen('long',6,.072)
        for short in [screen('partial',3,.072,1),screen('partial',3,.078)]:
            self.assertEqual(screen_decisions([best,short],1)[0][0]['name'],'long')

    def test_no_saturated_riders_skips_cif_geometry(self):
        with TemporaryDirectory() as t:
            p=Path(t);(p/'case.res').write_text('SFAC C\nC1 1 .2 .3 .4 11 .04\nHKLF 4\nEND\n')
            (p/'case.cif').write_text('data_test\n')
            with patch('structure_diagnostics.structure',side_effect=AssertionError('geometry should be skipped')):
                self.assertEqual(find_sites(p),[])
