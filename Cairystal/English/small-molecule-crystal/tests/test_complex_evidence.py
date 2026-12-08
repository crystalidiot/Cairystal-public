import copy
from pathlib import Path
import tempfile
import unittest

import gemmi
from compare_diagnostic_trials import compare, comparison_basis
from population_stability import coordinate_spread, next_test, start_signature, varying_alerts
from test_metadata_state_and_comparison import trial


class PopulationEvidenceTests(unittest.TestCase):
    def test_detect_one_unstable_site_hidden_by_group_rms(self):
        cell=gemmi.UnitCell(10,10,10,90,90,90)
        coord={str(i):[i*.01,0,0] for i in range(20)}
        ids={n:('C',1 if int(n)<10 else 2,1 if int(n)<10 else -1) for n in coord}
        after=copy.deepcopy(coord);after['19'][1]=.03
        rms,parts,atoms,errors=coordinate_spread([('original',cell,coord,ids),('restart',cell,after,ids)])
        self.assertFalse(errors)
        self.assertLess(rms,.1)
        self.assertEqual(parts['1'],0)
        self.assertEqual(atoms[0]['atom'],'19')
        self.assertAlmostEqual(atoms[0]['distance_A'],.3)

    def test_substituted_element_or_part_cannot_masquerade_as_a_fixed_site(self):
        cell=gemmi.UnitCell(10,10,10,90,90,90);xyz={'C1A':[.1,0,0]}
        rms,_,peaks,errors=coordinate_spread([('a',cell,xyz,{'C1A':('C',1,1)}),('b',cell,xyz,{'C1A':('C',2,-1)})])
        self.assertIsNone(rms);self.assertFalse(peaks);self.assertIn('atom_identity_changed',errors)

    def test_changed_reflections_and_restraints_are_seen_but_start_value_is_exempt(self):
        with tempfile.TemporaryDirectory() as tmp:
            d=Path(tmp);ins=d/'case.ins';hkl=d/'case.hkl';hkl.write_text('same HKL')
            model='CELL 0.71073 10 10 10 90 90 90\nLATT 1\nFVAR 0.8 {}\nISOR .05 C1\nHKLF 4\nEND\n'
            ins.write_text(model.format(.2));a=start_signature(d,2)
            ins.write_text(model.format(.8));b=start_signature(d,2)
            self.assertNotEqual(a[0],b[0]);self.assertEqual(a[1],b[1])
            ins.write_text(model.format(.8).replace('ISOR .05','ISOR .01'));c=start_signature(d,2)
            self.assertNotEqual(b[1],c[1])
            hkl.write_text('a different HKL');self.assertNotEqual(c[1],start_signature(d,2)[1])

    def test_changed_sites_in_AB_at_same_count_and_missing_evidence(self):
        a=dict(code='234',level='B',atom_labels=['C1','C2'])
        b=dict(a,atom_labels=['C1','C3'])
        x=[{'name':'A','AB':[a,dict(code='183',level='A')]},{'name':'B','AB':[b]}]
        self.assertEqual(len(varying_alerts(x)),2)
        x[1]['AB']=[dict(a,atom_labels=['C2','C1'])]
        self.assertEqual(varying_alerts(x),[])
        x[1]['AB']=None
        self.assertIsNone(varying_alerts(x))

    def test_followup_targets_failure_that_prevents_interpretation(self):
        self.assertEqual(next_test(['start_range_too_narrow','local_site_start_dependence']),'repeat_matched_distinct_starts')
        self.assertEqual(next_test(['start_dependent_nonmetadata_AB']),'inspect_start_dependent_local_alerts')
        self.assertEqual(next_test([]),'stop_restarting_review_local_density_and_chemistry')


class TrialEvidenceTests(unittest.TestCase):
    def test_same_raw_HKL_different_OMIT_or_fit_count(self):
        a=trial();b=trial();b['comparison_context']['frozen_controls'].append(['OMIT','-1','4','5'])
        b['metrics']['unique']-=1
        r=compare(a,b)
        self.assertFalse(r['comparison_context_verified'])
        self.assertEqual(set(r['comparison_basis']['differences']),{'OMIT','fitted_count'})
        self.assertEqual(r['evidence_followup']['next_test'],'inspect_changed_conditions_before_comparing_fit')

    def test_active_solvent_mask_needs_matching_scattering_contribution(self):
        a=trial();a['comparison_context']['frozen_controls'].append(['ABIN'])
        b=copy.deepcopy(a)
        self.assertIn('missing_active_FAB_digest',comparison_basis(a,b)['differences'])
        a['comparison_context']['fab_sha256']='a'*64;b['comparison_context']['fab_sha256']='b'*64
        self.assertIn('fab_sha256',comparison_basis(a,b)['differences'])
        b['comparison_context']['fab_sha256']='a'*64
        self.assertTrue(comparison_basis(a,b)['matched'])

    def test_lower_R_with_NPD_is_a_conflict_even_if_alert_disappears(self):
        a=trial();b=trial();a['AB']=[dict(code='214',level='B',text='ADP')]
        b['metrics'].update(R1_observed=.02,NPD_atoms=1);b['parameters']+=10
        r=compare(a,b)
        self.assertEqual(r['evidence_followup']['next_test'],'compare_simpler_ADP_at_affected_site')
        self.assertEqual(set(r['evidence_followup']['observed_tradeoffs']),{'lower_R1','more_parameters','structural_alert_removed'})

    def test_completed_refinement_with_no_alert_report_resumes_validation(self):
        a=trial();b=trial();b['AB']=None
        r=compare(a,b)
        self.assertEqual(r['status'],'completed')
        self.assertEqual(r['classification'],'validation_evidence_incomplete')
        self.assertIsNone(r['AB_counts'])
        self.assertEqual(r['evidence_followup']['next_test'],'recover_local_validation_for_completed_models')
