import copy,json,tempfile,unittest
from pathlib import Path
from workflow_efficiency import stable_weight_model,bounded_recipe_trials,combined_hydrogen_plan

class EfficiencyTests(unittest.TestCase):
    def values(self):
        m=dict(R1_observed=.04,wR2=.10,GooF=1.05,unique=1000,NPD_atoms=0,last_abs_max_shift_esd=.001)
        return [.05,1.],[.051,1.01],dict(m),dict(execution_complete=True,review_reasons=[],metrics=m),dict(parameterization_unchanged=True,max_cartesian_shift_A=.0001,max_occupancy_change=0.,max_adp_component_change_A2=.0001)
    def test_stable_model_may_stop_without_claiming_equal_weights(self):
        self.assertTrue(stable_weight_model(*self.values()))
    def test_missing_or_bad_evidence_never_stops(self):
        for kind in ['shift','npd','gate','geometry','R','weights','unknown']:
            v=list(self.values())
            if kind=='shift':v[3]['metrics']['last_abs_max_shift_esd']=.05
            if kind=='npd':v[3]['metrics']['NPD_atoms']=1
            if kind=='gate':v[3]['review_reasons']=['chemical uncertainty']
            if kind=='geometry':v[4]['max_cartesian_shift_A']=.08
            if kind=='R':v[3]['metrics']['R1_observed']=.05
            if kind=='weights':v[1]=[.08,1]
            if kind=='unknown':v[2]['wR2']=None
            self.assertFalse(stable_weight_model(*v),kind)
    def test_budget_and_dedup_retain_unrun_alternatives(self):
        used={};seen=set();trials=[{'name':str(i),'kind':'adp','value':i} for i in range(4)]
        got,deferred=bounded_recipe_trials('adp',trials,used,seen,2)
        self.assertEqual(len(got),2);self.assertEqual(len(deferred),2)
        got2,deferred2=bounded_recipe_trials('adp',[dict(trials[0],name='duplicate')],used,seen,2)
        self.assertFalse(got2);self.assertIn('Identical',deferred2[0]['reason'])
        self.assertEqual(deferred[0]['trial'],trials[2])
    def test_prepare_H_and_names_keeps_coordinates_and_never_executes(self):
        graph={'atoms':[{'id':'c','element':'C','formal_charge':0,'hydrogens':3},{'id':'x','element':'Cl','formal_charge':0,'hydrogens':0}],'bonds':[['c','x',1]]}
        text='TITL synthetic\nCELL .71073 20 21 22 90 90 90\nZERR 1 .001 .001 .001 0 0 0\nLATT -1\nSFAC C H Cl\nUNIT 1 0 1\nFVAR 1\nC8 1 .2 .25 .3 11 .03\nCL7 3 .2885 .25 .3 11 .03\nHKLF 4\nEND\n'
        with tempfile.TemporaryDirectory() as td:
            d=Path(td);(d/'prepared').mkdir();(d/'session.json').write_text(json.dumps({'metadata':{'temperature_K':100,'cell_su':[.001]*3+[0]*3}}));p=d/'model.res';p.write_text(text)
            plan,h=combined_hydrogen_plan(d,p,graph,{'c':'C1','x':'CL1'},{'reason':'synthetic mapping','rename':{'C8':'C1','CL7':'CL1'},'cycles':20},'Known synthetic C-H count',d/'preview.res')
            self.assertEqual(plan['rename'],{'C8':'C1','CL7':'CL1'});self.assertEqual(plan['riding_h_counts'],{'C1':3})
            self.assertIn('C1 1 .2 .25 .3 11 .03',(d/'preview.res').read_text());self.assertEqual(p.read_text(),text)
            from crystal_session import edit_candidate
            merged,_=edit_candidate(d,p,plan)
            self.assertIn('HFIX',merged);self.assertIn('C1',merged);self.assertIn('UNIT 1 3 1',merged)

if __name__=='__main__':unittest.main()
