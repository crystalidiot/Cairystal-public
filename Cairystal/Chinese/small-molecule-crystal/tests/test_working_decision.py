"""Synthetic gates for graph-free work. No private models or network access."""
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
import gemmi
from working_decision import valence, symmetry_check, classify_alerts, route, short_view
from first_model_trial import peak_vector, open_sites
from routine_finish import riding_h_groups
from riding_evidence import supported_extension


class WorkingDecisionTests(unittest.TestCase):
    def test_ring_and_odd_deficit(self):
        elements={str(i):'C' for i in range(6)}
        bonds=[(str(i),str((i+1)%6),1.394) for i in range(6)]
        h=dict.fromkeys(elements,1)
        result=valence(elements,h,bonds)
        self.assertIsNone(result['issue'])
        self.assertEqual(3,len(result['one_possible_pi_matching']))
        self.assertEqual(valence(elements,h,bonds,budget=1)['issue'],'comparison_budget')
        h['2']=2
        self.assertEqual(valence(elements,h,bonds)['issue'],'valence')

    def test_quaternary_balance(self):
        elements={'N':'N',**dict.fromkeys('ABCD','C')}
        bonds=[('N',n,1.49) for n in 'ABCD']
        h=dict.fromkeys('ABCD',3)
        self.assertEqual(valence(elements,h,bonds)['issue'],'charge')
        elements['X']='I'
        self.assertEqual(valence(elements,h,bonds)['formal_charge'],{'N':1,'X':-1})
        self.assertEqual(valence(dict(elements,M='Zn'),h,bonds)['issue'],'chemistry_scope')

    def test_disconnected_guest_and_duplicate_bond(self):
        self.assertEqual(valence({'C':'C','O':'O'},{'C':4,'O':2},[])['issue'],'components')
        self.assertEqual(valence({'C':'C','O':'O'},{'C':2},[('C','O',1.23)]*2)['issue'],'contact')

    def test_alerts_and_missing_evidence(self):
        alerts=[dict(level='B',code='196',type=1),dict(level='B',code='934',type=3)]
        after=dict(AB=alerts,counts={'A':0,'B':2})
        self.assertEqual(classify_alerts(after),['196B','934B'])
        alerts.extend([dict(level='A',type=1,code=n) for n in ('197','198')])
        with self.assertRaises(ValueError):
            classify_alerts(after)
        after['counts']['A']=2
        self.assertEqual(classify_alerts(after),['934B'])

    def test_single_absence_is_counted_and_duplicates_block_drafts(self):
        def hkl(h,k,l,i,s):
            return f'{h:4d}{k:4d}{l:4d}{i:8.2f}{s:8.2f}\n'
        info={'above_5sigma':1,'examples':[{'hkl':[0,1,0]}]}
        with TemporaryDirectory() as tmp:
            path=Path(tmp)/'model.hkl'
            records=''.join(hkl(n,1,2,100,1) for n in range(1,111))+hkl(0,1,0,6,1)
            path.write_text(records)
            self.assertEqual(symmetry_check(info,path,'P 21')['scope'],'isolated_warning')
            self.assertEqual(symmetry_check(info,path,'P 1')['scope'],'review')
            path.write_text(records+hkl(0,-1,0,2,1))
            self.assertEqual(symmetry_check(info,path,'P 21')['scope'],'review')
            self.assertEqual(symmetry_check(dict(info,above_5sigma=2),path,'P 21')['scope'],'review')

    def test_local_ready_never_implies_permission(self):
        d=dict(issues=[],sha256='x',tables={'zh':'a','en':'b'},symmetry='no_strong_rows')
        probe=dict(decision=d,candidate='working')
        self.assertEqual(route(probe,dict(deliver=False)),'working_model_ready')
        for options in ({},dict(deliver=True,authorize_iucr_upload=True)):
            self.assertEqual(route(probe,options),'review_before_delivery')
        for issue in ['symmetry','assignment','other_AB','charge','unknown']:
            d['issues']=[issue]
            self.assertNotEqual(route(probe,dict(deliver=False)),'working_model_ready')
        for missing in ['sha256','symmetry','issues','tables']:
            d['issues']=[]
            q={k:v for k,v in d.items() if k!=missing}
            self.assertEqual(route(dict(probe,decision=q),dict(deliver=False)),'inspect_trial')

    def test_directed_formyl_peak_and_negative_case(self):
        contacts=[dict(element='O',distance=1.21,vector_cart=[1.21,0,0]),
                  dict(element='C',distance=1.48,vector_cart=[-.74,1.282,0])]
        q=dict(id='Q1',distance=.93,height=.52,vector_cart=[-.465,-.805,0])
        self.assertEqual(supported_extension(contacts,[q])[0],43)
        for peaks in ([],[q,q],[dict(q,height=.2)],[dict(q,vector_cart=[0,0,1])]):
            self.assertIsNone(supported_extension(contacts,peaks))

    def test_methylene_needs_two_distinct_peaks(self):
        contacts=[dict(element='C',distance=1.445,vector_cart=[1,1,1]),
                  dict(element='N',distance=1.462,vector_cart=[1,-1,-1])]
        q=dict(id='Q1',distance=.93,height=.52,vector_cart=[-1,1,-1])
        b=dict(q,vector_cart=[-1,-1,1])
        self.assertIsNone(supported_extension(contacts,[q,b]))
        self.assertEqual(supported_extension(contacts,[q,dict(b,id='Q2')])[0],23)
        plan={'rename':{'C2':'C1'},'element_changes':{}}
        proposal={'unassigned':{},'groups':{'C2':{'extension':'methylene_CN'}}}
        self.assertTrue(open_sites(proposal,dict(plan=plan),[])['partial'])
        self.assertFalse(open_sites(proposal,dict(plan=plan,groups=proposal['groups']),[])['partial'])

    def test_cartesian_peak_frame_after_glide(self):
        cell=gemmi.UnitCell(8,10,11,90,107,90)
        q={'vector_cart':[.1,.9,-.2]}
        for x,y in zip(peak_vector(cell,q,'x+1/2,-y+1,z+1/2'),[.1,-.9,-.2]):
            self.assertAlmostEqual(x,y,places=8)
        self.assertEqual(peak_vector(cell,q),q['vector_cart'])

    def test_output_directives_do_not_hide_an_equivalent_pair(self):
        text=('CELL 0.71 8 9 10 90 90 90\nLATT 1\nSFAC C H\nUNIT 2 4\nFVAR 1\n'
              'C1 1 .2 .3 .4 11 .05\nAFIX 23\nH1A 2 .1 .2 .4 11 -1.2\n'
              'H1B 2 .2 .3 .5 11 -1.2\nACTA\nFMAP 2\nPLAN 60\nLIST 4\nAFIX 0\nHKLF 4\nEND\n')
        self.assertEqual(len(riding_h_groups(text)),1)
        for other in ['PART 1','DFIX 1.0 H1A C1','RESI 2','SADI C1 H1B']:
            self.assertFalse(riding_h_groups(text.replace('FMAP 2',other)))
        self.assertFalse(riding_h_groups(text.replace('AFIX 0\n','')))

    def test_brief_never_invents_local_counts(self):
        probe=dict(route='inspect_trial',reason='x'*500,logs='long'*30000)
        result=dict(specimen=dict(case_id='demo'),status='needs_attention')
        view=short_view(Path('run'),result,probe)
        self.assertIsNone(view['official_counts'])
        self.assertIsNone(view['local_AB'])
        self.assertNotIn('logs',view)
        self.assertLessEqual(len(view['error']),240)
