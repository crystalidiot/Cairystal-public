"""Offline gates and handoff tests, not a chemical-accuracy benchmark."""
import copy,json,tempfile,unittest
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch
import light_atom_screening as ls
import chemistry_handoff as ch


class ScreeningRules(unittest.TestCase):
    def setUp(self):
        self.p=[{'id':'C1_N','element_changes':{'C1':'N'}}]
        self.site={'label':'C1','chemical_context':'ordinary_or_unclassified','flags':[],
            'Ueq':.03,'geometric_contacts':[{'label':'C2','element':'C','Ueq':.03,'distance':1.5}],
            'contact_angles_not_bond_orders':[]}
        self.review={'sites':[self.site]}
        self.region={'label':'C1','density_at_atom':.02,'local_max':.08,'local_min':-.07}
        self.density={'grid_rms':.1,'regions':[self.region]}
        self.detail={'label':'C1','adp_type':'ANI','non_positive_definite':False,'principal_rms_axis_ratio':1.4}
        self.config=ls.settings()

    def decide(self,**kw):
        return ls.filter_proposals(self.p,self.review,self.density,[self.detail],self.config,**kw)

    def assert_retained(self):self.assertEqual(self.decide()[0],self.p)

    def test_combined_pass_defers_not_accepts(self):
        selected,r=self.decide();self.assertEqual(selected,[])
        self.assertFalse(r['sites']['C1']['chemical_identity_confirmed'])
        self.assertFalse(r['sites']['C1']['protonation_decided'])

    def test_small_global_extrema_are_not_sufficient(self):
        self.density.update(grid_max=.01,grid_min=-.01)
        self.region['local_min']=-.5;self.assert_retained()

    def test_core_positive_or_negative_density(self):
        for value in [.21,-.21]:
            with self.subTest(value=value):self.region['density_at_atom']=value;self.assert_retained()

    def test_missing_negative_density(self):
        del self.region['local_min'];self.assert_retained()

    def test_no_q_peak_is_not_signed_density(self):
        self.density['regions']=[];self.assert_retained()

    def test_nan_and_boolean_are_not_measurements(self):
        for val in [None,float('nan'),float('inf'),True]:
            with self.subTest(val=val):self.region['local_min']=val;self.assert_retained()

    def test_noisy_map_cannot_loosen_absolute_limit(self):
        self.density['grid_rms']=.2;self.assert_retained()

    def test_sigma_is_additional_limit(self):
        self.density['grid_rms']=.01;self.assert_retained()

    def test_isotropic_or_npd_remains_compared(self):
        self.detail['adp_type']='ISO';self.assert_retained()
        self.detail['adp_type']='ANI';self.detail['non_positive_definite']=True;self.assert_retained()

    def test_elongation_remains_compared(self):
        self.detail['principal_rms_axis_ratio']=3;self.assert_retained()

    def test_low_and_high_relative_ueq(self):
        for val in [.015,.06]:
            with self.subTest(val=val):self.site['Ueq']=val;self.assert_retained()

    def test_isolated_oxygen_is_unresolved(self):
        self.site['geometric_contacts']=[];self.assert_retained()

    def test_geometry_outlier_is_retained(self):
        self.site['geometric_contacts'][0]['distance']=1.0;self.assert_retained()

    def test_angle_outlier_is_retained(self):
        self.site['contact_angles_not_bond_orders']=[{'angle_deg':50}];self.assert_retained()

    def test_coordination_and_cage_not_ordinary(self):
        for val in ['coordination','possible_multicenter_cage',None]:
            with self.subTest(val=val):self.site['chemical_context']=val;self.assert_retained()

    def test_review_flags_are_not_overruled(self):
        self.site['flags']=['wrong_element_suspected'];self.assert_retained()

    def test_forced_site_overrides_early_exit(self):
        self.assertEqual(self.decide(forced=['c1'])[0],self.p)

    def test_group_hypotheses_are_not_pruned(self):
        for p in [{'id':'oxo_Cl1','element_changes':{'C1':'O'}},
                  {'id':'paired','element_changes':{'C1':'N','C2':'C'}}]:
            with self.subTest(p=p):self.p=[p];self.assert_retained()

    def test_input_evidence_is_not_mutated(self):
        before=copy.deepcopy([self.p,self.review,self.density,self.detail])
        self.decide();self.assertEqual(before,[self.p,self.review,self.density,self.detail])


class NativeExportRules(unittest.TestCase):
    text='TITL model\nCELL .71073 10 10 10 90 90 90\nLATT 1\nSFAC C N O\nUNIT 8 4 4\nL.S. 12\nLIST 4\nACTA\nFMAP 2\nPLAN 20\nWGHT .05 1.2\nFVAR .1\nC1 1 .1 .2 .3 11 .04\nHKLF 4\nEND\n'

    def test_zero_cycle_export_keeps_scientific_parameters(self):
        rows=ls.records(ls.export_map_input(self.text));by={r[0]:r[1:] for r in rows}
        self.assertEqual(by['L.S.'],['0']);self.assertEqual(by['LIST'],['6'])
        self.assertEqual(by['WGHT'],['.05','1.2']);self.assertEqual(by['HKLF'],['4'])
        self.assertEqual(by['C1'],['1','.1','.2','.3','11','.04'])
        self.assertNotIn('ACTA',by)

    def test_coupled_or_restrained_scattering_uses_full_route(self):
        for extra in ['TWIN 1 0 0 0 -1 0 0 0 -1','ABIN','DFIX 1.5 C1 C2','ISOR C1','EXTI .01','+external.ins']:
            with self.subTest(extra=extra),self.assertRaises(ValueError):
                ls.export_map_input(self.text.replace('HKLF 4',extra+'\nHKLF 4'))

    def test_hklf5_not_silently_changed(self):
        with self.assertRaises(ValueError):ls.export_map_input(self.text.replace('HKLF 4','HKLF 5'))


class HandoffIntegration(unittest.TestCase):
    def run_screen(self,policy,selected=None,complete=True,max_trials=32):
        temp=tempfile.TemporaryDirectory();self.addCleanup(temp.cleanup)
        root=Path(temp.name);stage=root/'session/stages/source';stage.mkdir(parents=True)
        (stage/'model.res').write_text('fixture');state={'intake':{'elements':['C','N','O']}}
        atoms=[dict(label='C1',element='C',part=0,residue='0',inferred_cif_occupancy=1,geometric_site_multiplicity=4,general_multiplicity=4)]
        proposals=[dict(id='C1_'+e,element_changes={'C1':e},reason='test') for e in ['N','O']]
        scheduled=proposals if selected is None else [proposals[i] for i in selected]
        gate={'execution_complete':complete,'metrics':{'R1_observed':.03},'review_reasons':[]}
        with patch.object(ch.cp,'checked'),patch('hydrogen_plan.model_context',return_value=(atoms,{'C1':set()},{})),\
             patch.object(ch.cp,'read',return_value={'atoms':[],'tools':{'shelxl':{'path':'shelxl'}}}),\
             patch.object(ch,'propose_changes',return_value=(proposals,[])),\
             patch.object(ch,'run_step') as step,patch('refinement_gate.assess',return_value=gate),\
             patch.object(ls,'screen',return_value=(scheduled,{'status':'screened'})) as triage,\
             patch.object(ch.cp,'save'):
            r=ch.screen(root,state,SimpleNamespace(source='source',name='trial',mode='all',comparison_policy=policy,
                        force_sites=[],max_trials=max_trials,cycles=12))
        return r,step,triage,state

    def test_exhaustive_never_uses_new_shortcut(self):
        r,step,triage,_=self.run_screen('exhaustive');triage.assert_not_called()
        self.assertEqual(step.call_count,3);self.assertEqual(len(r['trials']),3)

    def test_adaptive_runs_same_baseline_then_selected_trials(self):
        r,step,triage,_=self.run_screen('adaptive',[1]);self.assertEqual(step.call_count,2)
        self.assertEqual([x['id'] for x in r['trials']],['baseline','C1_O'])
        self.assertEqual(r['comparison_counts']['avoided_candidates'],1)
        self.assertTrue(str(triage.call_args.args[0]).endswith('trial_0'))
        for call in step.call_args_list:
            self.assertEqual(call.args[3],'source');self.assertEqual(call.args[5]['cycles'],12)

    def test_no_contrasts_does_not_claim_final_delivery(self):
        r,step,_,state=self.run_screen('adaptive',[])
        self.assertEqual(step.call_count,1);self.assertEqual(r['status'],'screened_no_contrasts_needed')
        self.assertTrue(r['ranking_is_not_acceptance']);self.assertEqual(state['status'],'needs_scientific_review')

    def test_failed_baseline_uses_full_comparison(self):
        r,step,triage,_=self.run_screen('adaptive',[],False);triage.assert_not_called()
        self.assertEqual(step.call_count,3);self.assertEqual(r['screening']['status'],'fallback_exhaustive')

    def test_budget_never_truncates_scheduled_hypotheses(self):
        r,step,_,_=self.run_screen('adaptive',None,True,1)
        self.assertEqual(r['status'],'needs_review');self.assertEqual(step.call_count,1)
        self.assertEqual(len(r['scheduled_proposals']),2)


if __name__=='__main__':unittest.main()
