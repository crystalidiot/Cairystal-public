"""Synthetic gate tests. No crystal files or online calls."""
import unittest
from pathlib import Path

from conditional_setting import eligible,decide
from donor_competition import supports_oh,ring_signature
from working_decision import route
from crystal_autorun import next_result,brief_result
from riding_evidence import inversion_bridge


class ConditionalSelection(unittest.TestCase):
    def setUp(self):
        self.peak=dict(max_z=6.4,above_5sigma=1,relative_to_positive_median=.02)
        self.absences=dict(measured_rows=600,rows_gt5=2,strong=[self.peak,self.peak.copy()])
        self.model=dict(stage='a',origin='initial',absence=self.absences,problems=[])
        self.packet=dict(skipped_nonpositive_sigma=0,status='conflicting_absences',
                         models=[self.model,dict(problems=['npd'])])
        self.fit=dict(status='compared',signed_indices=500,raw_rows=4400,input_rows=4500,
                      models={'parent':dict(relative_error=.09),'test':dict(relative_error=.089)})
        self.alt=dict(stage='test',checked=True,stable=True,max_distance_A=.03,equivalent_fit=True)
        self.pred=dict(alternative='test',covered=1,peaks=[dict(scaled_Fc2=.2,sigma=.6,delta_over_input_sigma=6)])
        self.probe=dict(candidate='candidate',source='a',route='working_model_ready',
                        decision=dict(issues=[],sha256='fingerprint',local_source='a',symmetry='review',
                                      pending_review=['symmetry'],tables={'zh':'a','en':'b'}))
    def test_conditional_only_after_other_checks(self):
        self.assertTrue(eligible(['symmetry'],self.packet,'a'))
        for extra in ('other_AB','assignment','repeated_host','components','open_sites','refinement'):
            self.assertFalse(eligible(['symmetry',extra],self.packet,'a'))
        for change in (dict(errors=['error']),dict(skipped_nonpositive_sigma=1),
                       dict(models=[self.model,dict(problems=[])]),dict(status='competing_stable')):
            self.assertFalse(eligible(['symmetry'],dict(self.packet,**change),'a'))

    def test_concentrated_strong_or_repeated_signal(self):
        for change in (dict(max_z=8),dict(relative_to_positive_median=.10),dict(above_5sigma=2)):
            self.absences['strong'][1]=dict(self.peak,**change)
            self.assertFalse(eligible(['symmetry'],self.packet,'a'))

    def test_missing_coverage_remains_pending(self):
        self.packet.update(status='missing_absence_coverage',working_source='a')
        self.assertFalse(eligible(['unobserved_absences'],self.packet,'a'))
        self.absences.update(measured_rows=0,rows_gt5=0,strong=[])
        self.assertTrue(eligible(['unobserved_absences'],self.packet,'a'))
        self.assertFalse(eligible(['unobserved_absences'],self.packet,'b'))

    def test_competitor_disagrees_or_controls_missing(self):
        self.assertTrue(decide(self.fit,[self.alt],[],0))
        for change in (dict(checked=False),dict(max_distance_A=.16),dict(equivalent_fit=False)):
            self.assertFalse(decide(self.fit,[dict(self.alt,**change)],[],0))
        self.assertFalse(decide(self.fit,[],[],0))
        self.assertFalse(decide(dict(self.fit,raw_rows=3600),[self.alt],[],0))
        self.fit['models']['test']['relative_error']=.07
        self.assertFalse(decide(self.fit,[self.alt],[],0))

    def test_predictable_violations_do_not_pass(self):
        self.assertTrue(decide(self.fit,[self.alt],[self.pred],1))
        self.assertFalse(decide(self.fit,[self.alt],[self.pred],2))
        self.assertFalse(decide(self.fit,[self.alt],[],1))
        self.pred['peaks'][0]['scaled_Fc2']=1.
        self.assertFalse(decide(self.fit,[self.alt],[self.pred],1))

    def test_local_drafts_do_not_authorize_delivery(self):
        self.assertEqual(route(self.probe,dict(deliver=False)),'working_model_ready')
        for options in [{},dict(deliver=True,authorize_iucr_upload=True)]:
            self.assertEqual(route(self.probe,options),'review_before_delivery')
        for change in [dict(local_source='b'),dict(pending_review=['valence']),dict(tables={}),
                       dict(pending_review=[]),dict(issues=['other_AB'])]:
            altered=dict(self.probe,decision=dict(self.probe['decision'],**change))
            self.assertNotEqual(route(altered,dict(deliver=False)),'working_model_ready')

    def test_short_summary_keeps_cautions(self):
        result=dict(working_trial=self.probe,status='working_model_ready',specimen={'case_id':'trial'})
        view=next_result(Path('sample'),result)
        self.assertNotIn('result',view)
        self.assertIn('result',brief_result(Path('sample'),result))
        self.assertIn('消光',view['note'])
        self.assertEqual(view['pending_review'],['symmetry'])
        self.assertIsNone(view['official_counts'])
        self.probe['decision']['error']='corrupt'
        self.assertEqual(next_result(Path('sample'),result),brief_result(Path('sample'),result))

    def test_inversion_self_bond(self):
        def edge(label,d,v,op='x,y,z'):
            return dict(element='C',label=label,distance=d,vector_cart=v,symmetry=op,translation=[0,0,0])
        edges=[edge('A',1.49,[1,0,0],'-x,-y,-z'),edge('B',1.39,[-.5,.866,0]),edge('C',1.39,[-.5,-.866,0])]
        self.assertTrue(inversion_bridge('A',edges))
        self.assertFalse(inversion_bridge('B',edges))
        self.assertFalse(inversion_bridge('A',edges[:-1]))
        edges[-1]['distance']=1.5
        self.assertFalse(inversion_bridge('A',edges))

    def test_ring_must_close_and_be_distinct(self):
        el=dict.fromkeys('abcdef','C')
        el.update(n='N',x='F')
        adj={x:{} for x in el}
        for a,b in zip('abcdefnd','bcdefaax'):
            adj[a][b]=adj[b][a]=1.38
        atoms,tag=ring_signature('n',el,adj)
        self.assertEqual(atoms,set('abcdef'))
        self.assertIn(('F',),tag)
        adj['a']['b']=adj['b']['a']=1.5
        self.assertIsNone(ring_signature('n',el,adj))

    def test_oxygen_requires_comparison_and_donor_support(self):
        control=dict(control='original',source='x',alternatives=['a','b','c'])
        rows=[dict(name=k,metrics=dict(R1_observed=r,wR2=2*r),hkl_sha256='same',
                   hydrogen=dict(donors={'x':dict(residual_distance=.12)}),dmin=-.2,dmax=6*r)
              for k,r in zip(['original','a','b','c'],[.06,.05,.045,.04])]
        self.assertTrue(supports_oh(rows,control))
        self.assertFalse(supports_oh(rows[1:],control))
        for change in (dict(held='error'),dict(hkl_sha256='different'),dict(dmax=.6),
                       dict(hydrogen=dict(donors={'x':dict(residual_distance=.4)}))):
            self.assertFalse(supports_oh(rows[:-1]+[dict(rows[-1],**change)],control))
