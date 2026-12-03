import unittest,tempfile,json,math
from pathlib import Path
from unittest.mock import patch
import gemmi,numpy as np
from chain_rebuild import internal,chain_paths,verified_context
from disorder_native import update_text,viable_candidate,freeze_unstable_h,run_native
from symmetry_repair import project,mirror_text
from crystal_runtime import records
from audit_occupancy import audit

class DisorderMainlineTests(unittest.TestCase):
 def test_internal_distance_and_angle(self):
  for t in [-180,-60,0,47.25,60]:
   a,b,c=np.array([0.,1.,0.]),np.zeros(3),np.array([1.,0.,0.]);p=internal(a,b,c,t)
   self.assertAlmostEqual(np.linalg.norm(p-c),1.52)
   self.assertAlmostEqual(math.degrees(math.acos(np.dot((b-c)/np.linalg.norm(b-c),(p-c)/np.linalg.norm(p-c)))),112)
 def test_collinear_is_not_a_defined_torsion(self):
  with self.assertRaisesRegex(ValueError,'Collinear'):internal([0,0,0],[1,0,0],[2,0,0],60)
 def test_chain_uses_reviewed_single_bonds(self):
  by={str(i):{'element':'C','hydrogens':3 if i==4 else 2}for i in range(1,5)};by['0']={'element':'N','hydrogens':0}
  adj={str(i):{}for i in range(5)}
  for i in range(4):adj[str(i)][str(i+1)]=adj[str(i+1)][str(i)]=1
  self.assertEqual(chain_paths(by,adj),[('0',['1','2','3','4'])]);adj['2']['3']=adj['3']['2']=2;self.assertFalse(chain_paths(by,adj))
 def test_context_requires_actual_origin(self):
  with self.assertRaisesRegex(ValueError,'provenance'):verified_context('.',{'origin':'guessed'})
 def test_context_rejects_foreign_hkl(self):
  with tempfile.TemporaryDirectory() as d:
   p=Path(d);(p/'case.hkl').write_text('current data')
   with self.assertRaisesRegex(ValueError,'different reflection'):verified_context(p,{'origin':'supplied_2d','hkl_sha256':'wrong'})
 def test_titl_and_list_are_always_present(self):
  text=update_text('CELL .71 10 10 10 90 90 90\nSFAC C H\nUNIT 2 6\nFVAR 1\nC1 1 .1 .2 .3 11 .04\nHKLF 4\nEND\n')
  self.assertTrue(text.startswith('TITL '));self.assertIn('LIST 4',text);self.assertIn('L.S. 20',text)
 def test_weight_suggestion_retained(self):
  text=update_text('CELL .71 10 10 10 90 90 90\nWGHT .1 0\nFVAR 1\nHKLF 4\nEND\nWGHT .2 3\n')
  self.assertIn('WGHT .2 3',text);self.assertNotIn('WGHT .1 0',text)
 def test_freeze_only_unstable_rotating_group(self):
  text='AFIX 137\nH1A 2 .1 .2 .3 11 -1.5\nAFIX 0\n';new,event=freeze_unstable_h(text,'Mean shift/esd = .05 Maximum = 2.4 for tors H1A')
  self.assertEqual(event['new_afix'],3);self.assertIn('AFIX 3',new)
  self.assertEqual(freeze_unstable_h(text,'Mean shift/esd = .0 Maximum = .01 for tors H1A'),(text,None))
 def valid(self):return {'status':'refined_candidate','validation_complete':True,'metrics':{'NPD_atoms':0,'last_abs_max_shift_esd':.001,'R1_observed':.06}}
 def test_promote_preserves_fit(self):
  with patch('disorder_native.assess',return_value={'metrics':{'R1_observed':.07}}):self.assertTrue(viable_candidate('.',self.valid()))
 def test_missing_validation_and_nan_never_promoted(self):
  with patch('disorder_native.assess',return_value={'metrics':{'R1_observed':.07}}):
   for key,value in [('NPD_atoms',1),('last_abs_max_shift_esd',.5),('R1_observed',float('nan')),('R1_observed',.2)]:
    r=self.valid();r['metrics'][key]=value;self.assertFalse(viable_candidate('.',r))
   r=self.valid();r['validation_complete']=False;self.assertFalse(viable_candidate('.',r))
 def test_missing_baseline_fit_cannot_promote(self):
  with patch('disorder_native.assess',return_value={'metrics':{}}):self.assertFalse(viable_candidate('.',self.valid()))
 def fixture(self,p):
  p.mkdir();atoms=[('C1',.1,.2,.3),('C2',.1,-.2,.3),('C3',.4,0,.2)]
  (p/'case.res').write_text('TITL synthetic\nCELL .71 10 10 10 90 90 90\nZERR 1 0 0 0 0 0 0\nLATT -1\nSFAC C\nUNIT 3\nFVAR 1\n'+''.join(f'{k} 1 {x} {y} {z} 11 .04\n'for k,x,y,z in atoms)+'HKLF 4\nEND\n')
  (p/'case.cif').write_text('data_synthetic\n_cell_length_a 10\n_cell_length_b 10\n_cell_length_c 10\n_cell_angle_alpha 90\n_cell_angle_beta 90\n_cell_angle_gamma 90\n_space_group_name_H-M_alt \'P 1\'\nloop_\n_space_group_symop_operation_xyz\n\'x,y,z\'\nloop_\n_atom_site_label\n_atom_site_type_symbol\n_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\n_atom_site_occupancy\n_atom_site_U_iso_or_equiv\n'+''.join(f'{k} C {x} {y} {z} 1 .04\n'for k,x,y,z in atoms))
  return p
 def test_project_conserves_composition_and_special_occupancy(self):
  with tempfile.TemporaryDirectory() as d:
   p=self.fixture(Path(d)/'base');sg=gemmi.SpaceGroup('P m');text,change=project(p,{'space_group':sg.xhm(),'operations':[o.triplet()for o in sg.operations()]})
   rows=records(text);keys=[r[0]for r in rows];self.assertLess(keys.index('LATT'),keys.index('SFAC'));self.assertLess(keys.index('SYMM'),keys.index('SFAC'))
   (p/'projected.res').write_text(text);a=audit(p/'projected.res',gemmi);self.assertFalse(a['unit_discrepancies']);self.assertEqual(a['modeled_unit_cell_composition']['C'],3)
   special=next(x for x in a['atoms'] if x['label']=='C3');self.assertEqual(special['inferred_cif_occupancy'],1);self.assertEqual(special['effective_encoded_sof'],10.5)
 def test_existing_restraints_not_silently_rebound(self):
  with tempfile.TemporaryDirectory() as d:
   p=self.fixture(Path(d)/'base');f=p/'case.res';f.write_text(f.read_text().replace('FVAR','DFIX 1.52 .02 C1 C2\nFVAR'));sg=gemmi.SpaceGroup('P m')
   with self.assertRaisesRegex(ValueError,'restraint'):project(p,{'space_group':sg.xhm(),'operations':[o.triplet()for o in sg.operations()]})
 def test_no_map_does_not_spawn_blind_native_work(self):
  from disorder_auto import mainline_trial
  with patch('audit_occupancy.audit',return_value={'atoms':[]}),patch('disorder_auto.resolve') as run:
   self.assertEqual(mainline_trial(Path('.'),{},'source',Path('unused'))['status'],'not_applicable');run.assert_not_called()
 def test_branched_graph_not_forced_into_alkyl_chain(self):
  by={str(i):{'element':'C','hydrogens':3 if i else 0}for i in range(5)};adj={str(i):{'0':1}for i in range(1,5)};adj['0']={str(i):1 for i in range(1,5)};self.assertFalse(chain_paths(by,adj))
if __name__=='__main__':unittest.main()
