import unittest
from types import SimpleNamespace
import gemmi
import numpy as np
from guest_paths import guest_prior,image_near,qualified,same_solution,carbon_names
from guest_fourier import directions,extend,traced


class GuestPaths(unittest.TestCase):
    def test_ambiguous_identity(self):
        for text in ('unknown guest','guest not phytyl acetate','perhaps phytyl acetate',
                     'guest phytyl acetate or another lipid'):
            self.assertIsNone(guest_prior({'chemical_prior':text}))

    def test_supplied_identity(self):
        spec=guest_prior({'chemical_prior':'A host; guest phytyl acetate. Occupancy unknown.'})
        self.assertEqual(spec['steps'],2)
        self.assertFalse(spec.get('terminal'))

    def test_supplied_scope(self):
        s=dict(basis='supplied graph',endpoints=['C1'],next_saturated_carbons=7)
        self.assertEqual(guest_prior({'guest_chain':s})['steps'],3)
        for key,value in [('next_saturated_carbons',True),('next_saturated_carbons',13),
                          ('terminal_methyl_at_step',8),('endpoints',[]),('endpoints','C1')]:
            with self.subTest(key=key,value=value),self.assertRaises(ValueError):
                guest_prior({'guest_chain':dict(s,**{key:value})})

    def test_symmetry_image_across_cell(self):
        cell=gemmi.UnitCell(10,11,12,90,100,90)
        np.testing.assert_allclose(image_near(cell,[.99,0,0],[.01,0,0]),[1.01,0,0])

    def test_search_angles_and_lengths(self):
        v=extend(np.zeros((1,3)),np.array([[1.,0.,0.]]))[0]-[1,0,0]
        np.testing.assert_allclose(np.linalg.norm(v,axis=1),1.52)
        self.assertEqual(set(np.round(np.degrees(np.arccos(-v[:,0]/1.52)))),{104,112,120})
        np.testing.assert_allclose(np.linalg.norm(directions(17),axis=1),1)

    def test_no_tail_in_blank_map(self):
        grid=SimpleNamespace(interpolate_position_array=lambda p:np.zeros(len(p)))
        self.assertEqual(traced(grid,np.array([[[0.,0.,0.],[1.5,0.,0.]]]),np.zeros(1),2,sigma=.1),[])

    def test_dedup_keeps_different_occupancies(self):
        cell=gemmi.UnitCell(10,10,10,90,90,90)
        def result(x,occ):
            return SimpleNamespace(heavy={'C1'},atoms={'C1':dict(element='C',part=1,Ueq=.1,occupancy=occ)},
                       at={'C1':np.array([x,0,0])},cell=cell,length=lambda a,b:float(np.linalg.norm(a-b))*10)
        self.assertTrue(same_solution(result(0,.5),result(1,.5)))
        self.assertFalse(same_solution(result(0,.5),result(1,.3)))
        self.assertFalse(same_solution(result(0,.5),result(.02,.5)))

    def test_hydrogen_labels_reserved(self):
        self.assertNotIn('CKL',carbon_names(SimpleNamespace(atoms={'HKLA':{}}),2))

    def test_declared_shared_carbon_only(self):
        from crystal_runtime import declared_shared_carbons
        a=dict(label='C1A',element='C',part=1,residue='0',geometric_site_multiplicity=2,general_multiplicity=2,effective_encoded_sof=21)
        b=dict(a,label='C1B',part=2,effective_encoded_sof=-21)
        audit=dict(atoms=[a,b],overlapping_orbit_groups=[dict(labels=['C1A','C1B'],summed_occupancy=1)])
        ties=[['EXYZ','C1A','C1B'],['EADP','C1B','C1A']]
        self.assertTrue(declared_shared_carbons(audit,ties))
        self.assertFalse(declared_shared_carbons(audit,ties[:1]))
        for patch in [dict(part=1),dict(element='N'),dict(effective_encoded_sof=-31),dict(geometric_site_multiplicity=1)]:
            self.assertFalse(declared_shared_carbons(dict(audit,atoms=[a,dict(b,**patch)]),ties))

    def test_broken_bond_cannot_pass_on_low_r(self):
        geometry=dict(new_occupancy_range=[.5,.5],minimum_new_Ueq=.05,maximum_new_Ueq=.1,closest_external_A=2.6,
                 max_conformer_separation_A=None,angles_deg=[110],min_nonbond_A=2.5,local_lengths_A=[1.52])
        metrics=dict(NPD_atoms=0,last_abs_max_shift_esd=.005,R1_observed=.02)
        self.assertTrue(qualified(geometry,metrics,.04))
        self.assertFalse(qualified(dict(geometry,local_lengths_A=[1.1]),metrics,.04))
