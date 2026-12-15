"""Synthetic connectivity, site population and provisional routing checks."""
import unittest
from collections import Counter
from unittest.mock import patch

from component_decision import can_preview_salt
from component_trials import verify_exchanges
from molecular_parts import equivalent,terminal,zinc_balance
from working_decision import route,valence,review_note


def connect(groups):
    edges={}
    for a,b,d in groups:
        edges.setdefault(a,{})[b]=d
        edges.setdefault(b,{})[a]=d
    return edges


class FragmentTests(unittest.TestCase):
    def test_equivalent_hydrogens(self):
        edges=connect([('A','B',1.413),('B','C',1.41),('D','E',1.44),('E','F',1.42)])
        el=dict.fromkeys(edges,'C')
        self.assertIsNotNone(equivalent('ABC','DEF',edges,el,{}))
        self.assertIsNone(equivalent('ABC','DEF',edges,el,{'D':1}))
        self.assertIsNone(equivalent('ABC','DEF',edges,dict(el,D='N'),{}))
        edges['F']['E']=edges['E']['F']=1.64
        self.assertIsNone(equivalent('ABC','DEF',edges,el,{}))

    def test_terminal_pair_excludes_acid_or_ester(self):
        el={'a':'C','b':'O','c':'O','d':'C'}
        edges=connect([('a','b',1.22),('a','c',1.24),('a','d',1.47)])
        self.assertEqual(terminal('a',el,edges,{}),(['b','c'],'d'))
        self.assertIsNone(terminal('a',el,edges,{'c':1}))
        edges['b']['x']=1.5
        self.assertIsNone(terminal('a',el,edges,{}))

    def test_nitro_resonance_charge(self):
        el=dict(A='C',B='N',C='O',D='O')
        b=[('A','B',1.48),('B','C',1.23),('B','D',1.23)]
        for key in ('C','D'):
            self.assertIsNone(valence(el,{'A':3},b,fixed={'B':1,key:-1})['issue'])
        self.assertIsNotNone(valence(el,{'A':3},b)['issue'])
        self.assertEqual(valence(el,{'A':3},b,fixed={'C':1})['issue'],'charge_scope')

    def salt(self):
        edges=connect([(a,b,1.37) for a,b in zip('Nabcde','abcdeN')])
        edges.update(X={},Y={})
        el=dict.fromkeys(edges,'C')
        el.update(N='N',X='Cl',Y='Cl',Z='Zn')
        coord={'Z':[(k,dict(distance=2.27,vector_cart=v)) for k,v in
                    zip('XXYY',[(1,1,1),(1,-1,-1),(-1,1,-1),(-1,-1,1)])]}
        mult=dict(X=4,Y=4,Z=2)
        return el,edges,Counter(N=1),coord,mult,4

    def test_special_multiplicity_and_halide_balance(self):
        args=self.salt()
        z=zinc_balance(*args)
        self.assertEqual(z['cell_negative_charge'],-4)
        args[4]['Z']=4
        self.assertIsNone(zinc_balance(*args))

    def test_zinc_coordination_and_wrong_proton_count(self):
        args=self.salt()
        args[2]['N']=0
        self.assertIsNone(zinc_balance(*args))
        args=self.salt()
        args[3]['Z'].pop()
        self.assertIsNone(zinc_balance(*args))

    def test_charge_matched_countermodel_cannot_change_other_sites(self):
        trial=dict(name='a',plan=dict(rename={},element_changes={}),groups={'x':1,'z':1},
                   hydrogen={'count':2},hkl_sha256='u',metrics=dict(R1_observed=.04,wR2=.12))
        alt=dict(trial,name='b',comparison_only=True,groups={'y':1,'z':1},metrics=dict(R1_observed=.042,wR2=.13))
        plan=dict(control='a',donors=['x'],empty='y',alternatives=[dict(name='b',removed='x')])
        with patch('component_trials.site_signal',return_value=[{}]):
            self.assertTrue(verify_exchanges([trial,alt],plan))
            for change in (dict(groups={'y':1,'z':2}),dict(hkl_sha256='different'),dict(held='failure'),
                           dict(metrics=dict(R1_observed=.038,wR2=.12))):
                self.assertFalse(verify_exchanges([trial,dict(alt,**change)],plan))
        with patch('component_trials.site_signal',return_value=[]):
            self.assertFalse(verify_exchanges([trial,alt],plan))

    def test_pending_draft_requires_both_records(self):
        d=dict(proton_supported=True,issues=[],pending_review=['salt_charge_and_protons','low_angle_gap'],
               local_source='a',low_angle_gap=3,other_AB=['910B'],symmetry='no_strong_rows',sha256='z',
               tables=dict(zh='x',en='y'))
        probe=dict(source='a',decision=d,candidate='c')
        self.assertIn('910 B',review_note(probe))
        self.assertEqual(route(probe,dict(deliver=False)),'working_model_ready')
        self.assertEqual(route(probe,dict(deliver=True,authorize_iucr_upload=True)),'review_before_delivery')
        for change in (dict(proton_supported=False),dict(low_angle_gap=0),dict(other_AB=['230B']),dict(local_source='b')):
            self.assertEqual(route(dict(probe,decision=dict(d,**change)),dict(deliver=False)),'inspect_trial')

    def test_unexplained_or_large_low_angle_gap_stays_open(self):
        parts=dict(zinc={'metal':'Zn'},all_fragments_close=True,density=[-.4,.6])
        evidence=dict(issues=['assignment','other_AB'],non_metadata_AB=['910B'],
                      symmetry={'scope':'no_strong_rows'},low_angle_evidence={'count':4})
        controls=dict(supported=True,assumptions=parts['zinc'],control='trial',donors=['a'])
        trial=dict(name='trial',plan=dict(element_changes={'a':'N'}),groups={'a':{'peak':{}}})
        report=dict(source='x',provisional='trial',proton_controls=controls,metrics={'unique':600},trials=[trial],
                    absence_screen={'measured_absent_rows':2},hydrogen=dict(donors={'a':dict(residual_distance=.18)}))
        preference=dict(status='working_preference',working_source='x')
        self.assertTrue(can_preview_salt(evidence,report,parts,preference))
        for change in (dict(low_angle_evidence=None),dict(low_angle_evidence={'count':20}),
                       dict(non_metadata_AB=['910B','230B']),dict(issues=['symmetry'])):
            self.assertFalse(can_preview_salt(dict(evidence,**change),report,parts,preference))
        self.assertFalse(can_preview_salt(evidence,report,parts,dict(preference,status='competing_stable')))
