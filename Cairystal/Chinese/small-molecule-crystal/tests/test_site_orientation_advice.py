import tempfile
import unittest
from pathlib import Path

import gemmi
import numpy as np
from orientation_guidance import absence_classes
from site_arms import arms, localize
from site_fragment_fit import fit, site_rotations
from site_fragment_trial import carbon_h, template
from site_pose_review import align, assess


class FlatGrid:
    def interpolate_position_array(self, points):
        return np.zeros(len(points))


class SiteAdviceTests(unittest.TestCase):
    elements=['N','C','C','C','C','C','C','C','Cl']
    edges=[(0,1),(1,2),(0,3),(3,4),(0,5),(5,6),(0,7),(7,8)]

    def test_zero_or_featureless_density_does_not_pose_a_fragment(self):
        self.assertEqual(localize(FlatGrid(),np.zeros(3),self.elements,self.edges,np.zeros((9,3))),[])
        self.assertEqual(fit(FlatGrid(),np.zeros(3),[np.eye(3)],[np.ones((3,3))],['C']*3),[])

    def test_terminal_element_and_H_must_match(self):
        items=dict(el=self.elements,edges=self.edges,h=[0,2,3,2,3,2,3,2,0],conformers=[np.ones((9,3)).tolist()])
        self.assertEqual(template({'template':items})[3],0)
        items['h'][-1]=3
        with self.assertRaises(ValueError):template({'template':items})

    def test_methylenes_and_methyl_H_geometry(self):
        center=np.zeros(3)
        for neighbors,count,radius in [([[1.,0,0]],3,.96),([[1.,0,0],[-.33,.94,0]],2,.97)]:
            hs=carbon_h(center,neighbors)
            self.assertEqual(len(hs),count)
            np.testing.assert_allclose(np.linalg.norm(hs,axis=1),radius)
        with self.assertRaises(ValueError):carbon_h(center,[[1,0,0],[-1,0,0]])

    def test_fractional_special_position_stabilizer(self):
        cell=gemmi.UnitCell(8,9,10,90,90,90)
        ops=list(gemmi.SpaceGroup('P m m m').operations())
        self.assertEqual(len(site_rotations(cell,ops,[.5,0,.34],.001)),4)
        self.assertEqual(len(site_rotations(cell,ops,[.51,.01,.34],.001)),1)

    def test_orbit_weighted_intensity_is_counted_once(self):
        with tempfile.TemporaryDirectory() as folder:
            path=Path(folder)/'x.hkl'
            rows=[(0,1,0,12,1),(0,-1,0,12,1),(0,2,0,100,1),(0,0,0,0,0)]
            path.write_text(''.join(f'{h:4}{k:4}{l:4}{i:8.2f}{s:8.2f}\n' for h,k,l,i,s in rows))
            out=absence_classes(path,gemmi.SpaceGroup('P 21/c'))
            self.assertEqual((out['measured_forbidden_orbits'],out['above10']),(1,1))

    def test_equivalent_arms_may_swap_but_one_atom_cannot_rotate_independently(self):
        rng=np.random.default_rng(19)
        a=rng.normal(0,.08,(9,3))
        _,branches=arms(self.elements,self.edges)
        b=-a[[0,3,4,1,2,5,6,7,8]]+[1,0,0]
        ops=list(gemmi.SpaceGroup('P -1').operations())
        cart=np.eye(3)*10
        np.testing.assert_allclose(align(a,b,0,branches,self.elements,ops,cart),0,atol=1e-10)
        b[-1]+=.12
        self.assertGreater(max(align(a,b,0,branches,self.elements,ops,cart)),.4)

    def test_haloform_tip_permutation_preserves_pose(self):
        from haloform_secondary import match_tips
        major=np.array([[1.,2,3],[0,0,0],[2,0,3],[-1,3,-2]])
        score,aligned=match_tips(major,major[[3,1,0,2]],1,[0,2,3])
        self.assertEqual(score,0)
        np.testing.assert_allclose(aligned,major)

    def test_fixed_coordinate_precision_does_not_hide_wrong_model(self):
        from crystal_runtime import compare_atom_loop
        text='CELL .71 8 9 10 90 90 90\nC1 1 11.193919 10.2 10.3 11.0 10.05000\nHKLF 4\n'
        block=gemmi.cif.read_string('data_test\nloop_\n_atom_site_label\n_atom_site_type_symbol\n_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\n_atom_site_occupancy\n_atom_site_U_iso_or_equiv\n_atom_site_adp_type\nC1 C 1.193920 .200000 .300000 1 .05000 Uiso\n').sole_block()
        audit=dict(atoms=[dict(label='C1',element='C',xyz=[1.193919,.2,.3],
                    inferred_cif_occupancy=1,sof_serialization_rounding_bound=0.)])
        compare_atom_loop(block,audit,text)
        block.find_values('_atom_site_fract_x')[0]='1.193928'
        with self.assertRaisesRegex(ValueError,'coordinate mismatch'):
            compare_atom_loop(block,audit,text)

    def test_omit_removes_manually_positioned_riding_H_and_rejects_free_H(self):
        from unittest.mock import patch
        from types import SimpleNamespace
        from site_map import omit_rows
        atom=dict(label='C1',element='C',part=0,residue='0',afix=0)
        hydrogen=dict(atom,label='H1',element='H',afix=3)
        m=SimpleNamespace(parsed={'atoms':[atom,hydrogen]},h={'C1':[]})
        with patch('site_map.edited_text') as edit:
            omit_rows(m,['C1'])
            self.assertEqual(m.h['C1'],[hydrogen])
            edit.assert_called_once()
            m.h['C1']=[];hydrogen['afix']=0
            with self.assertRaisesRegex(ValueError,'Unresolved H'):omit_rows(m,['C1'])

    def test_missing_control_means_inconclusive(self):
        out=assess({'controls':[]},{},[],0,[])
        self.assertFalse(out['shared_center_supported_as_working_choice'])
        self.assertNotIn('working_control',out)
