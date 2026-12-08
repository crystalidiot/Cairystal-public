import unittest
from types import SimpleNamespace
import numpy as np
from whole_molecule_disorder import bonds, fit, trace
from whole_chemistry import proposals, apply
from whole_shared_sites import candidates, merged


class WholeOrientationTest(unittest.TestCase):
    def test_hand_preserving_fit(self):
        a=np.array([[0.,0,0],[2,0,0],[.3,1,0],[.4,.3,2]])
        q=np.array([[0.,1,0],[-1,0,0],[0,0,1]])
        b=a@q+[2.,1,3]
        r,t=fit(a,b)
        np.testing.assert_allclose(a@r+t,b,atol=1e-9)
        r,_=fit(a,a*np.array([-1,1,1]))
        self.assertAlmostEqual(np.linalg.det(r),1)

    def test_rigid_placement_from_unordered_peaks(self):
        xyz=np.random.default_rng(719).normal(size=(11,3))*2
        q=np.array([[0.,1,0],[-1,0,0],[0,0,1]])
        target=xyz@q+[3,-2,1]
        perm=np.arange(len(xyz))[::-1]
        found=trace(xyz,target[perm],np.ones(len(xyz)))
        self.assertTrue(any(row['matched']==len(xyz) and row['rms_A']<1e-7 for row in found))

    def test_absent_density_and_disconnected_skeleton(self):
        self.assertEqual(trace(np.zeros((10,3)),np.zeros((3,3)),np.ones(3)),[])
        with self.assertRaises(ValueError):
            bonds(np.array([[0.,0,0],[1.4,0,0],[8,2,1]]))

    def test_unknown_ring_n_is_a_competing_hypothesis(self):
        a=np.arange(6)*np.pi/3
        xyz=np.column_stack((1.39*np.sin(a),1.39*np.cos(a),np.zeros(6)))
        edges=[(i,(i+1)%6) for i in range(6)]
        opts=proposals(xyz,edges,['N']+['C']*5,{'C','H','N'})
        self.assertEqual({(r['elements'][0],r['hfix'][0]) for r in opts},{('C',43),('N',0)})
        self.assertEqual(proposals(xyz[:3],[(0,1),(1,2)],['C']*3,{'C','H'}),[])

    def test_mirror_types_h_and_molecular_unit(self):
        rows=[['SFAC','C','H','N'],['ZERR','4'],['UNIT','4','0','0'],['FVAR','.3','.8'],
              ['C01A','1','0','0','0','21','.06'],['C01B','1','.1','.2','.3','-21','.06']]
        plan=dict(elements=['N'],hfix=[0],cycles=[])
        result,groups=apply(rows,[['C01A'],['C01B']],plan)
        self.assertEqual(groups,[['N1A'],['N1B']])
        self.assertIn(['UNIT','0','0','4'],result)
        self.assertIn(['N1B','3','.1','.2','.3','-21','0.06'],result)

    def test_shared_oxygen_reassigns_part_and_restraints(self):
        m=SimpleNamespace(rows=[['PART','1'],['O1A','2','0','0','0','21','.05'],['PART','2'],
            ['O1B','2','.1','0','0','-21','.08'],['SADI','.03','O1A','C1A','O1B','C1B'],['PART','0']])
        rows=merged(m,[('O1A','O1B',.23)])
        self.assertIn(['O1A','2','0','0','0','11','.05'],rows)
        self.assertIn(['SADI','.03','O1A','C1A','O1A','C1B'],rows)
        self.assertFalse(any('O1B' in r for r in rows))
        with self.assertRaises(ValueError):
            candidates(m,[['C1A','C1A'],['C1B','C2B']])

