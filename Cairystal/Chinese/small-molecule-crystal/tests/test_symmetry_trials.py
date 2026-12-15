"""Unit tests with synthetic intensities and geometry; never access case data."""
import unittest
from tempfile import TemporaryDirectory
from pathlib import Path
import gemmi
from symmetry_evidence import absences, observations, family, classify_zone, intersection, forbidden_fit
from symmetry_control import coset,choose_subgroup
from symmetry_trials import verdict
from riding_evidence import amide_pair
from hydrogen_plan import predicted_unit_h
from first_model_trial import shortlist
from crystal_autorun import seal,seal_extension
from crystal_runtime import sha
from working_decision import route


class SymmetryTrialsTests(unittest.TestCase):
    def setUp(self):
        self.tmp=TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root=Path(self.tmp.name)
        self.hkl=self.root/'sample.hkl'
        self.sg=gemmi.SpaceGroup('P 21/c')

    def data(self,rows):
        self.hkl.write_text(''.join(f'{h:4}{k:4}{l:4}{i:8.2f}{s:8.2f}\n' for h,k,l,i,s in rows))
        return observations(self.hkl,sha(self.hkl))

    def test_forbidden_families_and_weak_repeats(self):
        a=self.data([(0,1,0,9,1),(0,-1,0,6,1),(0,1,0,-3,1),(2,0,1,8,1),
                     (0,3,0,5,1),(2,2,2,90,1),(2,0,3,80,0)])
        s=absences(a,self.sg)
        self.assertEqual((s['measured_rows'],s['families'],s['rows_gt5'],s['families_gt5']),(5,3,3,2))
        self.assertEqual(s['repeated_gt3'],1)
        self.assertEqual(s['by_zone']['0k0']['rows_gt5'],2)
        self.assertEqual(s['by_zone']['h0l']['rows_gt5'],1)
        self.assertEqual(a['skipped'],1)
        self.assertFalse(s['confirmed'])

    def test_signed_indices_not_merged_by_friedel_assumption(self):
        ops=gemmi.SpaceGroup('P 21').operations()
        self.assertNotEqual(family(ops,[0,1,0]),family(ops,[0,-1,0]))
        self.assertEqual(classify_zone(gemmi.SpaceGroup('C 2/c'),[1,0,2]),'centring')

    def test_never_treat_missing_zone_as_observed_zero(self):
        a=self.data([(3,4,1,50,1),(0,0,0,0,0),(0,3,0,20,1)])
        self.assertEqual(absences(a,self.sg)['evidence'],'not_observed')
        b=self.data([(0,3,0,0,1)])
        self.assertEqual(absences(b,self.sg)['evidence'],'no_strong_rows')
        self.assertEqual(b['end'],'EOF')
        self.assertEqual(a['end'],'000')

    def test_bad_data_and_wrong_digest_rejected(self):
        self.data([(1,2,3,50,1)])
        with self.assertRaises(ValueError):
            observations(self.hkl,'bad')
        self.hkl.write_text('   1   0   1    9.00    1.00  -1\n')
        with self.assertRaises(ValueError):
            observations(self.hkl,sha(self.hkl))

    def test_same_index_scale_and_duplicate_invariance(self):
        rows=[(n,2,3,n,1) for n in range(1,41)]
        x={(n,2,3):float(n) for n in range(1,43)}
        y={k:v*2 for k,v in x.items()}
        y.pop((1,2,3))
        a=intersection(self.data(rows+rows),{'x':x,'y':y})
        self.assertEqual((a['signed_indices'],a['raw_rows']),(39,78))
        self.assertEqual(a['models']['y']['scale'],.5)
        self.assertEqual(a['models']['x']['relative_error'],0)
        self.assertEqual(intersection(self.data(rows),{'x':x,'y':{}})['status'],'insufficient_coverage')

    def test_control_predictions_preserve_missing_and_forbidden(self):
        a=self.data([(0,1,0,12,1),(2,0,1,8,1),(4,0,3,15,1)])
        parent=dict(stage='base',absence=absences(a,self.sg))
        alt=dict(stage='b',group='P 21',problems=[])
        common=dict(status='compared',models={'b':dict(scale=2)})
        [p]=forbidden_fit(parent,[parent,alt],{'b':{(2,0,1):3}},common)
        self.assertEqual((p['covered'],p['still_gt5']),(1,0))
        self.assertEqual({x['status'] for x in p['peaks']},{'estimated','not_measured_in_list4','also_forbidden'})

    def test_index_two_choices_keep_correct_operations(self):
        for group in ('P 21/c','P 21/n','P 21/a'):
            sg=gemmi.SpaceGroup(group)
            for zones,number in [(['0k0'],7),(['h0l'],4),(['0k0','h0l'],2)]:
                g,shift=choose_subgroup(sg,dict(by_zone={s:{'rows_gt5':2} for s in zones}))
                self.assertEqual(g.number,number)
                self.assertNotEqual(coset(sg,g,shift).triplet(),'x,y,z')
        self.assertIsNone(choose_subgroup(gemmi.SpaceGroup('C 2/c'),{}))
        with self.assertRaises(ValueError):
            coset(self.sg,gemmi.SpaceGroup('P 21'),gemmi.Op())

    def test_singular_model_cannot_win_on_low_r(self):
        rows=[dict(stage='parent',group='P 21/c',origin='initial',absence=dict(rows_gt5=0,measured_rows=30),problems=[]),
              dict(stage='alternative',group='P 21',origin='initial',problems=['npd'])]
        common=dict(status='compared',raw_rows=90,input_rows=100,models={'parent':dict(relative_error=.071),'alternative':dict(relative_error=.069)})
        self.assertEqual(verdict(rows,common,[]),('working_preference','parent'))
        rows[0]['absence']['measured_rows']=0
        self.assertEqual(verdict(rows,common,[]),('missing_absence_coverage','parent'))
        rows[0]['absence'].update(rows_gt5=2,measured_rows=10)
        self.assertEqual(verdict(rows,common,[]),('conflicting_absences',None))
        rows[1]['problems']=[]
        self.assertEqual(verdict(rows,common,[]),('competing_stable',None))
        self.assertEqual(verdict(rows,common,['failed']),('incomplete',None))

    def test_limited_intersection_or_fit_conflict_no_auto_choice(self):
        r=[dict(group='high',origin='initial',problems=[],stage='a',absence={'rows_gt5':0,'measured_rows':10}),
           dict(group='low',origin='generated',problems=['shift'],stage='b')]
        c=dict(status='compared',input_rows=100,raw_rows=8,models={'a':dict(relative_error=.15),'b':dict(relative_error=.07)})
        self.assertEqual(verdict(r,c,[]),('limited_overlap',None))
        c['raw_rows']=90
        self.assertEqual(verdict(r,c,[]),('conflicting_fit',None))

    def test_no_fast_path_for_ambiguous_small_model(self):
        c=dict(stage='a',metrics=dict(NPD_atoms=0,isotropic_nonH_atoms=0,R1_observed=.05,last_abs_max_shift_esd=.001),
               initial_review={'sha256':'x'},atom_sites=5,hydrogen_sites=0)
        self.assertIsNone(shortlist([c]))
        self.assertIs(shortlist([c],'a'),c)
        self.assertIsNone(shortlist([c],'b'))
        self.assertEqual(route(dict(candidate='x',decision=dict(issues=['unobserved_absences'])),dict(deliver=False)),'check_absence_coverage')

    def test_two_coplanar_peaks_for_terminal_amide(self):
        def edge(label,el,d,v):
            return dict(label=label,element=el,distance=d,vector_cart=v,symmetry='x,y,z',translation=[0,0,0])
        nn=[edge('C1','C',1.34,[1,0,0])]
        bonds={'C1':[edge('N1','N',1.34,[-1,0,0]),edge('O1','O',1.23,[.5,.866,0]),edge('C2','C',1.5,[.5,-.866,0])]}
        q=dict(id='Q1',height=.5,distance=.88,vector_cart=[-.5,.866,0])
        p=dict(q,id='Q2',vector_cart=[-.5,-.866,0])
        def check(peaks):return amide_pair(nn,peaks,bonds,{'C1':[]})
        self.assertEqual(len(check([p,q])),2)
        for peaks in ([p],[p,p],[p,dict(q,vector_cart=[-.5,0,.866])],[p,dict(q,height=.2)]):
            self.assertIsNone(check(peaks))
        acc={'atoms':[dict(element='N',label='N1',part=0,residue='0',geometric_site_multiplicity=4,
                           general_multiplicity=4,inferred_cif_occupancy=1,unit_cell_contribution=4)]}
        self.assertEqual(predicted_unit_h({'N1':2},['HFIX 93 N1'],acc),8)
        with self.assertRaises(ValueError):
            predicted_unit_h({'N1':1},['HFIX 93 N1'],acc)

    def test_old_stages_cannot_change_in_comparison(self):
        root=self.root
        p=root/'pipeline'
        p.mkdir()
        f=p/'original'
        f.write_text('old')
        state={'pipeline_seal':seal(p)}
        s=p/'symmetry_trials'
        s.mkdir()
        (s/'comparison.json').write_text('{}')
        seal_extension(root,state,'symmetry_trials')
        f.write_text('tampered')
        with self.assertRaises(ValueError):
            seal_extension(root,state,'symmetry_trials')
