"""No specimen data or installed executables required."""
import csv
import tempfile
import unittest
from pathlib import Path

import gemmi
from absence_followup import classify, trace
from conditional_setting import followup, verify_weights
from crystal_runtime import sha
from symmetry_control import riding_groups
from symmetry_evidence import observations, absences
from working_decision import route


class FollowUp(unittest.TestCase):
    def setUp(self):
        self.ok=dict(checked=True,stable=True,stage='test',group='P 21')
        self.common=dict(status='compared',signed_indices=110,raw_rows=155,input_rows=160,
                         models={'test':{'scale':2.0}})
        self.atoms=[dict(label='O1',element='O'),dict(label='H1',element='H',xyz=[.1,.2,.3])]
        self.rows=[x.split() for x in ['O1','AFIX 147','H1 1 .1 .2 .3 11 -1.5','LIST 4','PLAN 60','AFIX 0']]

    def test_same_weight_echo(self):
        with tempfile.TemporaryDirectory() as td:
            root=Path(td)
            def write(name,line):
                (root/name).write_text('CELL 1 5 5 5 90 90 90\n'+line+'\nHKLF 4\nEND\nWGHT 9 9\n','ascii')
            basis=['0.1','14.181201']
            write('model.ins','WGHT .100 14.181201')
            write('model.res','WGHT .1 14.181202')
            verify_weights(root,basis)
            for row in ('WGHT .1 14.181203','WGHT .1','WGHT .1 NaN','WGHT .1 ?','',
                        'WGHT .1 14.181201\nWGHT .1 14.181201'):
                write('model.res',row)
                with self.assertRaises(ValueError):
                    verify_weights(root,basis)
            write('model.res','WGHT .1 14.181201')
            write('model.ins','WGHT .1 14.181202')
            with self.assertRaises(ValueError):
                verify_weights(root,basis)

    def test_riding(self):
        self.assertEqual(riding_groups(self.rows,self.atoms),{'O1':[(147,[.1,.2,.3],'-1.5')]})

    def test_bad_groups(self):
        for value in ('AFIX 2','AFIX 137','AFIX 0','AFIX 147 1.1','AFIX 23'):
            with self.assertRaises(ValueError):
                riding_groups([['O1'],value.split(),*self.rows[2:]],self.atoms)
        for rows in (self.rows[:-1],self.rows[2:],self.rows[:2]+[['H1','1','.1','.2','.3','11','.04'],['AFIX','0']]):
            with self.assertRaises(ValueError):
                riding_groups(rows,self.atoms)

    def test_scope(self):
        packet=dict(status='competing_stable',skipped_nonpositive_sigma=0,models=[
            dict(stage='a',origin='initial',problems=[],absence={'families_gt5':4})])
        d=dict(fragments=dict(all_fragments_close=True))
        self.assertTrue(followup(['symmetry','assignment'],packet,'a',d))
        for issue in ['open_sites','refinement','other_AB','fragment_review']:
            self.assertFalse(followup(['symmetry',issue],packet,'a',d))
        self.assertFalse(followup(['symmetry'],packet,'b',d))
        self.assertFalse(followup(['symmetry'],packet,'a',{}))
        self.assertFalse(followup(['symmetry'],dict(packet,skipped_nonpositive_sigma=2),'a',d))

    def test_thresholds(self):
        self.assertEqual(classify(self.ok,self.common,6,6,6),'check_frames')
        self.assertEqual(classify(self.ok,self.common,6,6,5),'compare_settings')
        for common in (dict(self.common,signed_indices=50),dict(self.common,raw_rows=100),dict(status='unscalable')):
            self.assertEqual(classify(self.ok,common,6,6,6),'incomplete_coverage')
        self.assertEqual(classify(self.ok,self.common,6,5,5),'incomplete_coverage')
        self.assertEqual(classify(dict(self.ok,stable=False),self.common,6,6,0),'unstable_control')
        self.assertEqual(classify(dict(self.ok,checked=False),self.common,6,6,6),'invalid_control')

    def test_trace(self):
        with tempfile.TemporaryDirectory() as td:
            root=Path(td)
            src=root/'data.hkl'
            src.write_text('\n'+''.join(f'{0:4}{0:4}{l:4}{i:8.2f}{s:8.2f}\n'
                for l,i,s in [(1,1,0),(1,8,1),(-1,-2,1),(1,5,1),(2,80,2),(3,6,1),(0,0,0)]),'ascii')
            before=sha(src)
            data=observations(src,before)
            sg=gemmi.SpaceGroup('P 21/c')
            evidence=absences(data,sg)
            dest=root/'test.csv'
            result=trace(dest,data,sg,evidence,self.ok,self.common,{(0,0,1):1})
            self.assertEqual(result['rows'],4)
            self.assertEqual(result['above5'],2)
            self.assertEqual(result['covered'],1)
            self.assertEqual(result['still_gt5'],1)
            self.assertEqual(result['outcome'],'incomplete_coverage')
            with dest.open(encoding='utf-8-sig') as handle:
                rows=list(csv.DictReader(handle))
            self.assertEqual([int(r['HKL_line']) for r in rows],[3,7,5,4])
            self.assertEqual(rows[1]['scaled_Fc2'],'')
            self.assertEqual(float(rows[0]['delta_over_sigma']),6)
            self.assertEqual(rows[2]['above5'],'False')
            self.assertEqual(sha(src),before)
            self.assertFalse(result['omit_applied'])

    def test_not_an_approval(self):
        for stage,action in [('unstable_control','inspect_unstable_subgroup'),('invalid_control','inspect_setting_control'),
                             ('check_frames','check_raw_frames'),('compare_settings','compare_stable_settings')]:
            decision=dict(issues=['assignment','symmetry'],absence_check={'outcome':stage})
            probe=dict(decision=decision,candidate=True)
            self.assertEqual(route(probe,dict(deliver=False)),action)
            self.assertEqual(route(probe,dict(deliver=True)),action)
        self.assertEqual(route(dict(candidate=True,decision=dict(issues=['symmetry'],setting_error='failed')),{}),
                         'inspect_setting_control')
