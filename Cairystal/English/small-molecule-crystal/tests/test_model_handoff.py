import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from crystal_runtime import records
from crystal_session import edit_candidate
from shelx_input_preflight import prepare_native_input, render_records, restore_zerr, zerr_card
from staged_graph_trials import screen_all
from test_graph_assignment import trial
from test_hydrogen_rules import MODEL
from twin_search_reuse import comparable, job_cache, location


class ModelHandoffTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)

    def test_hfix_scoped_continuation_with_inline_comment(self):
        targets = ['C'+str(i) for i in range(32)]
        scoped = 'HFIX_2 43 0.95 =\n    '+' '.join(targets)+' ! original comment\n'
        text = MODEL.replace('FVAR 1', scoped+'FVAR 1')
        fixed, receipt = prepare_native_input(text)
        self.assertEqual(records(text), records(fixed))
        self.assertIn('REM original comment', fixed)
        self.assertTrue(receipt['wrapped_hfix_lines'])
        self.assertLessEqual(max(map(len,fixed.splitlines())),80)
        self.assertIn(' =\n',render_records([['HFIX_2','43',*targets]]))

    def test_zerr_matches_parent_and_preserves_uncertainties(self):
        parent = MODEL.replace('LATT -1','ZERR 4 .001 .002 .003 0 .01 0\nLATT -1')
        self.assertEqual(zerr_card(records(restore_zerr(MODEL,parent))),zerr_card(records(parent)))
        for different in (parent.replace('LATT -1','LATT 1'),parent.replace('HKLF 4','HKLF 5'),MODEL):
            with self.assertRaises(ValueError):
                restore_zerr(MODEL,different)

    def test_explicit_asu_bookkeeping_supplies_z_without_su(self):
        (self.root/'prepared').mkdir()
        (self.root/'session.json').write_text('{"metadata":{}}')
        source = self.root/'model.res'
        source.write_text(MODEL)
        text,_ = edit_candidate(self.root,source,{'asu_formula_bookkeeping':True})
        self.assertEqual(zerr_card(records(text)),['ZERR','1'])
        ordinary,_ = edit_candidate(self.root,source,{})
        self.assertIsNone(zerr_card(records(ordinary)))

    def test_probe_comparison_clear_tie_and_different_data(self):
        def screen(second_r,n):
            gates = [trial('a',.05),trial('b',second_r)]
            gates[1]['metrics']['unique']=n
            candidates=[{'id':g['id'],'plan':{}} for g in gates]
            with patch('staged_graph_trials.run_candidate',
                       side_effect=[((g['id'],g['id'],g),[],[]) for g in gates]):
                return screen_all(self.root,{},self.root,'src','match',candidates,{})[1]
        self.assertEqual(screen(.07,1200),{'b'})
        self.assertFalse(screen(.051,1200))
        self.assertFalse(screen(.07,1000))

    def test_h_only_twin_reuse_invalidates_other_changes(self):
        old,new = self.root/'old.res',self.root/'new.res'
        before=MODEL.replace('HKLF 4','AFIX 43\nH1 2 .2 .3 .4 11 -1.2\nAFIX 0\nHKLF 4')
        old.write_text(before)
        after=before.replace('H1 2 .2','H1 2 .21')
        new.write_text(after)
        self.assertEqual(comparable(old,new)['changed_H_records'],1)
        for altered in (after.replace('SFAC C H','SFAC N H'),after.replace('LATT -1','LATT 1'),
                        after.replace('C1 1 .1','C1 1 .3'),before.replace('C1 1 .1','C1 1 .1001'),
                        after.replace('C1 1 .1 .2 .3 11','C1 1 .1 .2 .3 10.5')):
            new.write_text(altered)
            self.assertIsNone(comparable(old,new))

    def test_hkl_and_alert_severity_change_twin_cache_key(self):
        first_job=self.root/'job1'
        other_job=self.root/'job2'
        self.assertNotEqual(job_cache(first_job),job_cache(other_job))
        self.assertEqual(job_cache(first_job/'h1',first_job),job_cache(first_job/'h2',first_job))
        with self.assertRaises(ValueError):
            job_cache(other_job,first_job)
        hkl=self.root/'current.hkl'
        hkl.write_text('one')
        binary=Path(__file__)
        tools={'platon':binary,'shelxl':binary}
        def key(code,level):
            return location(self.root,hkl,[dict(code=code,level=level)],{'run':True,'signals':['987']},tools,20)
        first=key('987','B')
        self.assertNotEqual(first,key('987','A'))
        hkl.write_text('two')
        self.assertNotEqual(first,key('987','B'))
        self.assertIsNone(key('919','B'))
