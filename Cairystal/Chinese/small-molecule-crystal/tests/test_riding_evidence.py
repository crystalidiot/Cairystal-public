"""Synthetic tests. Do not use archived models to test an evidence screen."""
import math
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest

import gemmi
from convergence_trend import ONLY_REASON
from crystal_autorun import seal, seal_first_trial
from first_model_trial import absence_screen, common_weight, place_observed, shortlist
from riding_evidence import carbon_code, donor_code, oxygen_contrast, ring_contrasts


def bond(angle, length, symbol='C', label='C1'):
    a=math.radians(angle)
    return dict(element=symbol,label=label,vector_cart=[length*math.cos(a),length*math.sin(a),0],
                distance=length,symmetry='x,y,z',translation=[0,0,0])


class EvidenceTests(unittest.TestCase):
    def test_vinyl_extension_requires_density(self):
        from riding_evidence import extra_carbon
        v=[bond(60,1.33),bond(-60,1.52)]
        self.assertIsNone(extra_carbon(v,[]))
        q=dict(bond(180,.96),id='Q1',height=.40)
        self.assertEqual(extra_carbon(v,[q])[0],43)
        self.assertIsNone(extra_carbon(v,[q,q]))

    def test_alkyl_iodide_needs_two_distinct_peaks(self):
        from riding_evidence import extra_carbon
        v=[bond(55,1.50,'N'),bond(-55,2.18,'I')]
        def peak(n,z):
            return dict(bond(180,1.),vector_cart=[-.6,0,z],height=.38,id=n)
        self.assertIsNone(extra_carbon(v,[peak('Q1',.8)]))
        self.assertIsNone(extra_carbon(v,[peak('Q1',.8),peak('Q1',-.8)]))
        self.assertEqual(extra_carbon(v,[peak('Q1',.8),peak('Q2',-.8)])[0],23)

    def test_unmodelled_carbon_flag_even_without_alerts(self):
        from first_model_trial import open_sites
        row={'plan':{'rename':{'C009':'C2'},'element_changes':{}}}
        self.assertTrue(open_sites({'unassigned':{'C009':'ambiguous'}},row,[])['partial'])
        self.assertTrue(open_sites({'unassigned':{}},row,[{'code':'315'}])['partial'])
        self.assertFalse(open_sites({'unassigned':{}},row,[{'code':'183'}])['partial'])

    def test_hybridization(self):
        self.assertEqual(carbon_code([bond(0,1.52)]),137)
        self.assertEqual(carbon_code([bond(0,1.52),bond(111,1.53)]),23)
        self.assertEqual(carbon_code([bond(0,1.40),bond(119,1.38)]),43)
        self.assertIsNone(carbon_code([bond(0,1.21,'O')]))
        self.assertIsNone(carbon_code([bond(0,1.52,'Cu')]))
        self.assertIsNone(carbon_code([bond(0,1.39),bond(165,1.38)]))

    def test_planar_and_tetrahedral_carbons(self):
        self.assertIsNone(carbon_code([bond(i,1.52) for i in (0,120,240)]))
        rows=[bond(0,1.54),bond(109,1.54),dict(bond(0,1.54),vector_cart=[-.51,-.69,1.28])]
        self.assertEqual(carbon_code(rows),13)

    def test_oxygen_requires_unique_direction_and_noncarbonyl_length(self):
        q=dict(bond(106,.83),height=.62)
        self.assertEqual(donor_code('O',[bond(0,1.36)],[q])[0],147)
        self.assertIsNone(donor_code('O',[bond(0,1.36)],[q,q]))
        self.assertIsNone(donor_code('O',[bond(0,1.23)],[q]))
        self.assertIsNone(donor_code('O',[bond(0,1.36)],[]))

    def test_nitrogen_direction_from_peak(self):
        edges=[bond(60,1.36),bond(-60,1.37)]
        self.assertEqual(donor_code('N',edges,[dict(bond(180,.9),height=.4)])[0],43)
        self.assertIsNone(donor_code('N',edges,[dict(bond(12,.9),height=.6)]))
        self.assertIsNone(donor_code('N',edges,[dict(bond(159,.9),height=.31)]))

    def test_explicit_direction_replaces_planar_group_without_double_counting(self):
        ins='TITL example\nCELL .71 10 10 10 90 90 90\nSFAC C H N\nUNIT 1 1 1\nHFIX 43 N1\nN1 3 .1 .2 .3 11 .05\nHKLF 4\nEND\n'
        groups={'N7':dict(hfix=3,peak=dict(vector_cart=[.89,0,0],distance=.89))}
        text=place_observed(ins,groups,{'rename':{'N7':'N1'}},gemmi.UnitCell(10,10,10,90,90,90))
        self.assertNotIn('HFIX 43',text)
        self.assertIn('AFIX 3',text)
        self.assertIn('HX1 2 0.1880000',text)
        self.assertIn('UNIT 1 1 1',text)

    def test_bridge_needs_multiple_controls(self):
        edges={};metals={};elements={}
        for i in range(3):
            c='C'+str(i)
            elements[c]='C';edges[c]=[bond(0,1.52)]
            for j in range(2):
                n=f'X{i}{j}'
                elements[n]='N' if i==j==0 else 'O'
                edges[c].append(bond(0,1.26,elements[n],n))
                edges[n]=[c];metals[n]=['M']
            value=oxygen_contrast(edges,metals,elements)
            if i<2:self.assertIsNone(value)
        self.assertEqual(value['label'],'X00')
        metals['X00']=[]
        self.assertIsNone(oxygen_contrast(edges,metals,elements))

    def test_short_acyclic_pair_does_not_trigger_ring_change(self):
        labels=list('abcdef')
        sites={s:SimpleNamespace(u_iso=.03 if s!='a' else .018) for s in labels}
        edges={s:[bond(0,1.35,label=labels[(i+j)%6]) for j in (-1,1)] for i,s in enumerate(labels)}
        plans={'a':dict(element='C',hfix=43,contacts=[])}
        self.assertEqual(len(ring_contrasts(edges,sites,plans)),1)
        edges['c']=[]
        self.assertFalse(ring_contrasts(edges,sites,plans))

    def test_competing_stable_models_do_not_trigger(self):
        c=dict(metrics=dict(NPD_atoms=0,isotropic_nonH_atoms=0,R1_observed=.054,
               last_abs_max_shift_esd=.003),initial_review=dict(sha256='example'),atom_sites=32,hydrogen_sites=0)
        self.assertIs(shortlist([c]),c)
        self.assertIsNone(shortlist([c,c]))
        self.assertIsNone(shortlist([dict(c,hydrogen_sites=1)]))
        self.assertIsNone(shortlist([dict(c,metrics=dict(c['metrics'],NPD_atoms=1))]))

    def test_absences_are_never_confirmed_by_missing_rows(self):
        with TemporaryDirectory() as d:
            p=Path(d)
            (p/'model.hkl').write_text('   0   1   0   30.00    3.00\n   0   2   0  100.00    1.00\n','ascii')
            g=gemmi.find_spacegroup_by_name('P 21/c')
            a=absence_screen(p,g)
            self.assertEqual(a['above_5sigma'],1)
            self.assertFalse(a['confirmed_space_group'])
            self.assertFalse(absence_screen(p,gemmi.find_spacegroup_by_name('P 1'))['confirmed_space_group'])

    def test_weight_retry_needs_two_eligible_siblings(self):
        with TemporaryDirectory() as d:
            p=Path(d)
            (p/'donors').mkdir()
            (p/'donors/model.res').write_text('HKLF 4\nEND\nWGHT 0.05 1.08\n','ascii')
            rows=[dict(name=n,hydrogen={'count':1},flags=[ONLY_REASON],occupancy_ok=True,
                       metrics={'last_abs_max_shift_esd':.04,'NPD_atoms':0}) for n in ('carbon','donors')]
            self.assertEqual(common_weight(p,rows),'0.05 1.08')
            rows[0]['flags'].append('other')
            self.assertIsNone(common_weight(p,rows))

    def test_checkpoint_allows_only_new_trial_products(self):
        with TemporaryDirectory() as d:
            root=Path(d);p=root/'pipeline';p.mkdir()
            file=p/'model.txt';file.write_text('base')
            state={'pipeline_seal':seal(p)}
            t=p/'first_model_trial';t.mkdir();(t/'report.txt').write_text('trial')
            seal_first_trial(root,state)
            self.assertEqual(seal(p),state['pipeline_seal'])
            file.write_text('other')
            with self.assertRaises(ValueError):seal_first_trial(root,state)

    def test_unrelated_new_file_fails_checkpoint(self):
        with TemporaryDirectory() as d:
            root=Path(d);p=root/'pipeline';p.mkdir()
            state={'pipeline_seal':seal(p)}
            (p/'unrelated.txt').write_text('unrelated')
            with self.assertRaises(ValueError):seal_first_trial(root,state)
