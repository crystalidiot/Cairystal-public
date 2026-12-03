import copy
import json
import math
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import gemmi
import numpy as np
import fragment_placement as f
from audit_occupancy import audit


class FragmentPlacementTests(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory();self.addCleanup(self.tmp.cleanup)
        self.root=Path(self.tmp.name);self.base=self.root/'base';self.base.mkdir()
        self.points=np.array([[1.39*math.cos(i*math.pi/3)+5,1.39*math.sin(i*math.pi/3)+5,5] for i in range(6)])
        self.spec={'schema':1,'provenance':'ideal hexagon generated analytically',
          'atoms':[{'id':str(i),'label':f'C{i+1}','element':'C','cart_A':p.tolist()} for i,p in enumerate(self.points)],
          'anchors':[{'id':str(i),'model':f'C{i+1}'} for i in range(3)],
          'bonds':[[str(i),str((i+1)%6)] for i in range(6)]}
        self.make_base(3)

    def make_base(self,n,peaks=True):
        cif=['data_test','_diffrn_radiation_wavelength 0.71073','_cell_length_a 10','_cell_length_b 10','_cell_length_c 10',
             '_cell_angle_alpha 90','_cell_angle_beta 90','_cell_angle_gamma 90',
             'loop_','_space_group_symop_id','_space_group_symop_operation_xyz',"1 'x,y,z'",'loop_',
             '_atom_site_label','_atom_site_type_symbol','_atom_site_fract_x','_atom_site_fract_y','_atom_site_fract_z',
             '_atom_site_U_iso_or_equiv','_atom_site_occupancy']
        res=['TITL sample with multiline title','   case.res','   created by SHELXL','CELL 0.71073 10 10 10 90 90 90','ZERR 1 .001 .001 .001 0 0 0','LATT -1','SFAC C','UNIT '+str(n),'WGHT 0.1','FVAR 1']
        for i,p in enumerate(self.points[:n]):
            xyz=' '.join(map(str,p/10));cif.append(f'C{i+1} C {xyz} .04 1');res.append(f'C{i+1} 1 {xyz} 11 .04')
        res+=['HKLF 4','END']
        if peaks:
            for i,p in enumerate(self.points[n:]):res.append(f"Q{i+1} 1 "+' '.join(map(str,p/10))+' 11 .05 2.0')
        (self.base/'case.res').write_text('\n'.join(res)+'\n','ascii')
        (self.base/'case.cif').write_text('\n'.join(cif)+'\n','ascii')
        (self.base/'case.hkl').write_text('   1   0   0  100.00    2.00\n   0   0   0    0.00    0.00\n','ascii')
        return {f'C{i+1}':{'label':f'C{i+1}','element':'C','xyz':(p/10).tolist(),'part':0,'residue':'0','afix':0,'encoded_sof':11} for i,p in enumerate(self.points[:n])}

    def test_three_anchor_recovery(self):
        r=f.proposals(self.base,self.spec)
        self.assertEqual(r['status'],'candidates_ready');self.assertEqual(len(r['candidates']),1)
        self.assertEqual(r['candidates'][0]['matched_sites'],3)
        self.assertFalse(r['automatic_adoption'])

    def test_two_anchor_axis_search(self):
        self.make_base(2);self.spec['anchors']=self.spec['anchors'][:2]
        r=f.proposals(self.base,self.spec)
        self.assertGreater(r['raw_poses'],10);self.assertTrue(r['candidates'])
        self.assertEqual(r['candidates'][0]['matched_sites'],4)

    def test_no_density_is_not_success(self):
        self.make_base(3,False)
        self.assertEqual(f.proposals(self.base,self.spec)['status'],'no_supported_pose')

    def test_wrong_template_distance(self):
        self.spec['atoms'][1]['cart_A'][0]+=1
        with self.assertRaisesRegex(ValueError,'Anchor distances'):f.proposals(self.base,self.spec)

    def test_collinear_three_anchors(self):
        with self.assertRaisesRegex(ValueError,'Collinear'):f.rigid_fit([[0,0,0],[1,0,0],[2,0,0]],[[0,0,0],[1,0,0],[2,0,0]])

    def test_rotation_is_proper_and_recovers_pose(self):
        pts=np.array([[0,0,0],[1,0,0],[0,1,0],[0,0,1.]])
        expected=pts@f.rotation([1,2,3],37)+[4,8,-3]
        rot,shift,rms=f.rigid_fit(pts,expected)
        self.assertAlmostEqual(np.linalg.det(rot),1);self.assertLess(rms,1e-10)
        reflected=pts*np.array([-1,1,1]);r,t,error=f.rigid_fit(pts,reflected)
        self.assertAlmostEqual(np.linalg.det(r),1);self.assertGreater(error,.1)

    def test_opposite_pair_rotation(self):
        src=np.array([[0,0,0],[2,0,0.]])
        dst=np.array([[1,1,1],[-1,1,1.]])
        r,t=f.align_pair(src,dst)
        self.assertTrue(np.allclose(src@r+t,dst));self.assertAlmostEqual(np.linalg.det(r),1)

    def test_duplicate_anchor_and_label_rejected(self):
        for variant in ['anchor','label','reserved']:
            s=copy.deepcopy(self.spec)
            if variant=='anchor':s['anchors'][1]['model']='C1'
            elif variant=='label':s['atoms'][3]['label']='C1'
            else:s['atoms'][3]['label']='ACTA'
            with self.assertRaises(ValueError):f.proposals(self.base,s)

    def test_missing_sfac_element(self):
        self.spec['atoms'][3]['element']='N'
        with self.assertRaisesRegex(ValueError,'SFAC'):f.proposals(self.base,self.spec)

    def test_disconnected_fragment(self):
        self.spec['bonds']=self.spec['bonds'][:2]
        with self.assertRaisesRegex(ValueError,'connected'):f.proposals(self.base,self.spec)

    def test_partial_anchor_rejected(self):
        p=self.base/'case.res';p.write_text(p.read_text().replace('11 .04','10.5 .04'))
        with self.assertRaisesRegex(ValueError,'full-occupancy'):f.proposals(self.base,self.spec)

    def test_periodic_anchor_unwrapping(self):
        cell=gemmi.UnitCell(10,10,10,90,90,90);existing=self.make_base(3)
        existing['C2']['xyz'][0]+=1
        pts,indices,_,_=f.validate_template(self.spec,existing,['C'])
        source,target,record=f.anchor_positions(cell,[gemmi.Op('x,y,z')],self.spec,existing,pts,indices)
        self.assertTrue(np.allclose(source,target));self.assertEqual(record[1]['shift'],[-1,0,0])

    def test_unknown_symmetry_rejected(self):
        self.spec['anchors'][0]['symmetry']='-x,y,z'
        with self.assertRaisesRegex(ValueError,'space group'):f.proposals(self.base,self.spec)

    def test_cif_res_symmetry_conflict(self):
        p=self.base/'case.cif';p.write_text(p.read_text().replace("1 'x,y,z'", "1 'x,y,z'\n2 '-x,-y,-z'"))
        with self.assertRaisesRegex(ValueError,'symmetry mismatch'):f.proposals(self.base,self.spec)

    def test_equivalent_lattice_translations_are_not_conflict(self):
        p=self.base/'case.cif';p.write_text(p.read_text().replace("1 'x,y,z'", "1 'x+1,y-1,z'"))
        self.assertEqual(f.proposals(self.base,self.spec)['status'],'candidates_ready')

    def test_symmetric_collision_and_special_position(self):
        cell=gemmi.UnitCell(10,10,10,90,90,90)
        bad,special=f.collision_checks(cell,[gemmi.Op('x,y,z'),gemmi.Op('-x,-y,-z')],{},[{'label':'C4','element':'C'}],[[0,0,0]])
        self.assertTrue(bad);self.assertTrue(special)

    def test_one_peak_cannot_support_many_sites(self):
        score,matches,n=f.match_score([[1,1,1],[1.1,1,1]],['C','C'],[],[],[{'xyz':[1,1,1],'height':2,'peak':'Q1'}],.5)
        self.assertEqual(len(matches),1)

    def test_ins_preserves_sfac_hkl_controls_and_updates_unit(self):
        pose=f.proposals(self.base,self.spec)['candidates'][0]
        text=f.candidate_ins(self.base,pose,self.root,12)
        self.assertIn('UNIT 6',text);self.assertIn('WGHT 0.1',text);self.assertIn('HKLF 4',text)
        self.assertNotIn('created by SHELXL',text);self.assertNotIn('case.res',text)
        self.assertEqual(text.count('TITL'),1);self.assertIn('LIST 4',text)
        path=self.root/'candidate.res';path.write_text(text,'ascii')
        self.assertFalse(audit(path,gemmi)['unit_discrepancies'])

    def test_run_keeps_hashes_and_rejects_output_reuse(self):
        path=self.root/'fragment.json';f.save(path,self.spec);out=self.root/'output'
        r=f.run(self.base,path,out)
        self.assertTrue(r['inputs_unchanged']);self.assertEqual(r['status'],'candidates_ready')
        with self.assertRaises(FileExistsError):f.run(self.base,path,out)
        with self.assertRaises(ValueError):f.run(self.base,path,self.base/'nested')

    def test_native_failure_records_logs_without_fake_metrics(self):
        pose=f.proposals(self.base,self.spec)['candidates'][0]
        with patch.object(f,'run_command',return_value={'returncode':1,'process_state':'finished','log':'process.log'}):
            result=f.trial(self.base,self.root/'trial',pose,'unavailable')
        self.assertEqual(result['status'],'failed');self.assertNotIn('metrics',result)
        self.assertIsNone(result['AB']);self.assertFalse(result['official_validation'])

    def test_invalid_budget(self):
        with self.assertRaises(ValueError):f.run(self.base,self.root/'missing.json',self.root/'out',step=0)

    def test_nan_template(self):
        self.spec['atoms'][0]['cart_A'][0]=float('nan')
        with self.assertRaisesRegex(ValueError,'Finite'):f.proposals(self.base,self.spec)


if __name__=='__main__':unittest.main()
