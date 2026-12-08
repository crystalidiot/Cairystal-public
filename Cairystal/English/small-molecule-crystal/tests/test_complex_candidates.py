import unittest
from unittest.mock import patch

import numpy as np

from aromatic_poses import correspond, rank, skeleton
from aromatic_secondary import secondary_poses
import gemmi
from json_cell import trial_seed
from measured_seed import MIN_PAIRS


class RingPoses(unittest.TestCase):
    def test_six_supported_atoms(self):
        template = skeleton('benzene')
        peaks = template + [2.89, 0, 0]
        hits = rank(template, peaks, list(range(6)))
        self.assertEqual(len(hits[0][2]), 6)
        self.assertLess(hits[0][0], 0.001)
        self.assertEqual(len(skeleton('naphthalene')), 10)

    def test_repeated_image_is_one_observation(self):
        points = skeleton('benzene')
        match, _ = correspond(points, points, ['Q1'] * 6)
        self.assertEqual(len(match), 1)
        self.assertFalse(rank(points, points[:2], ['Q1', 'Q2']))

    def test_ordered_ring_without_residual_peaks(self):
        template=skeleton('benzene')
        labels=['C'+str(i) for i in range(6)]
        atoms=[dict(label=s,element='C',occupancy=1.,res_context_status='matched',xyz=xyz.tolist())
               for s,xyz in zip(labels,(template+[2.89,0,0])/20)]
        args=(gemmi.UnitCell(20,20,20,90,90,90),[gemmi.Op('x,y,z')],atoms,[],np.zeros(3))
        self.assertEqual(secondary_poses(*args,labels,template),[])
        with self.assertRaisesRegex(ValueError,'once'):secondary_poses(*args,labels[:-1]+labels[:1],template)
        atoms[0]['occupancy']=.5
        with self.assertRaisesRegex(ValueError,'full-occupancy'):secondary_poses(*args,labels,template)


class CubicSeed(unittest.TestCase):
    def choose(self, missing_decision, pair_count):
        sparse = {'-x,-y,z', '-z,-x,y', '-z,x,-y', 'y,x,-z'}
        meta = {'cell': [20, 20, 20, 90, 90, 90]}
        data = {(i, i+2, i+4): (100., 1.) for i in range(1, MIN_PAIRS+2)}
        def score(op, measured):
            sparse_op = op.triplet() in sparse
            return dict(rotation=op.triplet(), pairs=pair_count if sparse_op else 100,
                        decision=missing_decision if sparse_op else 'supported')
        with patch('measured_seed.test_rotation', side_effect=score):
            lattice, ops, _ = trial_seed(meta, None, (data, 'test'))
        self.assertEqual(lattice, 4)
        return ops, meta['laue_screen']['inferred_by_closure']

    def test_sparse_products(self):
        ops, derived = self.choose('inconclusive', MIN_PAIRS-1)
        self.assertEqual((len(ops), len(derived)), (23, 4))

    def test_contradiction_and_borderline(self):
        for status in ('unsupported', 'inconclusive'):
            self.assertEqual(self.choose(status, MIN_PAIRS), ([], []))
