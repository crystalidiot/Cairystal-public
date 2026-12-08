import json
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch
import graph_assignment as ga
from staged_graph_trials import settled, broken_bonds, run_candidate
from test_graph_assignment import fixture, trial


class StageTests(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root=Path(self.tmp.name)
        self.plan={'reason':'graph test','cycles':20}
        self.gate=trial('a',.045)
        self.c={'id':'test','mapping':{}}

    def run_probe(self,side_effect=None,broken=()):
        with patch('crystal_pipeline.step',side_effect=side_effect) as step, patch('refinement_gate.assess'), patch('staged_graph_trials.assess',return_value=self.gate),patch('staged_graph_trials.broken_bonds',return_value=list(broken)):
            out,history,excluded=run_candidate(self.root,{},self.root,'src','test',self.c,self.plan,{},True)
        self.assertTrue(all(call.kwargs['publish_candidate'] is False for call in step.call_args_list))
        return history,excluded

    def test_high_gof_does_not_require_more_cycles_if_stationary(self):
        self.gate['metrics']['GooF']=2.4
        events,_=self.run_probe()
        self.assertEqual([e['cycles'] for e in events],[6])
        self.assertEqual(ga.select_trial([self.gate])['status'],'needs_review')

    def test_slow_candidate_retains_full_budget(self):
        self.gate['metrics']['last_abs_max_shift_esd']=.5
        events,excluded=self.run_probe()
        self.assertEqual([e['cycles'] for e in events],[6,14])
        self.assertEqual(events[1]['source'],'test_probe')
        self.assertFalse(excluded)

    def test_recoverable_native_error_retries_from_original(self):
        events,excluded=self.run_probe([OSError('failed native attempt'),None])
        self.assertEqual([e['cycles'] for e in events],[6,20])
        self.assertEqual(events[-1]['source'],'src')
        self.assertFalse(excluded)

    def test_missing_logs_or_unknown_controls_not_settled(self):
        for field,value in [('execution_complete',False),('review_reasons',['no-shift job'])]:
            self.assertFalse(settled(dict(self.gate,**{field:value})))

    def test_explicit_missing_required_bond(self):
        g={'atoms':[{'id':'a','element':'C'},{'id':'b','element':'N'}],'bonds':[['a','b',1]]}
        with patch('graph_assignment.geometry',return_value=([],{}, {('C1','N2'):2.8},{})):
            self.assertEqual(broken_bonds(None,g,{'a':'C1','b':'N2'})[0]['distance_A'],2.8)

    def test_independent_siblings_run_after_software_failure(self):
        src=self.root/'session/stages/src';src.mkdir(parents=True);(src/'model.res').write_text('test')
        graph=self.root/'graph.json';graph.write_text('{}')
        opts=SimpleNamespace(source='src',name='match',max_candidates=6,graph=graph,add_hydrogens=False,donor_basis='test')
        candidates=[dict(id=i,plan=self.plan,mapping={}) for i in ['one','two','three']]
        outcomes=[OSError('unreadable probe'),(('s2','s2',self.gate),[],[{'distance_A':3}]),(('s3','s3',self.gate),[],[]),OSError('full retry failed')]
        with patch('crystal_pipeline.checked'),patch('crystal_pipeline.timed',side_effect=lambda r,s,n,f,a:f()),patch('crystal_pipeline.save'),patch.object(ga,'propose',return_value={'status':'candidates_ready','candidates':candidates}),patch.object(ga,'hydrogen_scope',return_value=(0,[])),patch('staged_graph_trials.run_candidate',side_effect=outcomes) as calls,patch('staged_graph_trials.broken_bonds',return_value=[]),patch.object(ga,'model_context',return_value=([],{},{})),patch.object(ga,'generate',return_value={'status':'ready_for_refinement'}):
            result=ga.run_pipeline(self.root,{'status':'start'},opts)
        self.assertEqual(calls.call_count,4)
        self.assertEqual([call.args[5]['id'] for call in calls.call_args_list],['one','two','three','one'])
        self.assertEqual(result['unresolved_candidates'],['one'])
        self.assertEqual(result['rejected_candidates'],['two'])
        self.assertEqual(result['status'],'needs_review')

