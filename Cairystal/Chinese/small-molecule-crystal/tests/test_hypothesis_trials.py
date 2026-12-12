"""Synthetic checks only. No experimental model or external executable needed."""
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
import gemmi
import numpy as np

from axis_exchange import fit
from hypothesis_trials import measured_hand,route
from hypothesis_native import scalar,valid,single_formula
from peer_fragment import align_methyls,rotate,acceptable


class HypothesisTests(unittest.TestCase):
    def test_geometry_output_does_not_make_methyl_hydrogens_inequivalent(self):
        from routine_finish import riding_h_groups
        text=('CELL 0.71 8 9 10 90 90 90\nLATT 1\nSFAC C H\nUNIT 2 6\nBOND $H\n'
              'FVAR 1\nC1 1 .2 .3 .4 11 .05\nAFIX 137\nH1A 2 .1 .2 .4 11 -1.5\n'
              'H1B 2 .2 .3 .5 11 -1.5\nH1C 2 .4 .3 .1 11 -1.5\nAFIX 0\nHKLF 4\nEND\n')
        self.assertEqual(len(riding_h_groups(text)),1)
        for protected in ('SADI C1 H1A','ISOR $H','BOND $H H1B'):
            self.assertEqual(riding_h_groups(text.replace('BOND $H',protected)),{})

    def test_single_formula_requires_matching_unit_and_z(self):
        graph={'allow_equivalent_formula_units':True,
               'atoms':[dict(id='a',element='C',formal_charge=0,hydrogens=3),
                        dict(id='b',element='F',formal_charge=0,hydrogens=0)],'bonds':[['a','b',1]]}
        audit=dict(general_multiplicity=2,unit_discrepancies=[],
                   modeled_unit_cell_composition={'C':4,'H':12,'F':4})
        text='ZERR 2 0.001 0.001 0.001 0 0 0\nUNIT 4 12 4\nBOND\n'
        correct=single_formula(text,audit,graph)
        self.assertIn('ZERR 4 0.001',correct)
        self.assertIn('UNIT 4 12 4',correct)
        self.assertEqual(correct,single_formula(correct,audit,graph))
        with self.assertRaises(ValueError):
            single_formula(text.replace('ZERR 2','ZERR 6'),audit,graph)
        audit['modeled_unit_cell_composition']['H']=11
        with self.assertRaises(ValueError):
            single_formula(text,audit,graph)

    def test_no_comparison_of_accepted_or_incomplete_branches(self):
        data=dict(status='needs_review',effective_graph_sha256='g',assignment_review={'site_count':2},
                  trials=[dict(execution_complete=True,screening='common_fit_review') for _ in range(2)])
        self.assertEqual(route(data),'axis_exchange')
        self.assertIsNone(route(dict(data,status='ready_for_model_review')))
        self.assertIsNone(route(dict(data,effective_graph_sha256=None)))
        data['trials'][1]['execution_complete']=False
        self.assertIsNone(route(data))

    def test_split_hint_alone_never_opens_branch(self):
        brief=dict(split_hints=['C6'],parameter='U33 C6',hole={'e_A3':-.8,'distance_A':.5,'nearest':'C7'})
        data=dict(status='needs_review',effective_graph_sha256='g',assignment_review=brief,
                  trials=[dict(execution_complete=True,combined_H=True)])
        self.assertIsNone(route(data))
        brief['hole']['nearest']='C6'
        self.assertEqual(route(data),'peer_fragment')
        brief['hole']['distance_A']=1.5
        self.assertIsNone(route(data))

    def test_two_resolution_bands_needed(self):
        rng=np.random.default_rng(65)
        h=np.array([(i,j,k) for i in range(1,13) for j in range(1,13) for k in range(1,11)])
        calc=100*rng.exponential(1,(12,12,10))**2
        mates=calc.swapaxes(0,1).flatten()
        calc=calc.flatten()
        def screen(fraction,edge=10.03):
            cell=gemmi.UnitCell(10,edge,22,90,90,90)
            return fit(np.column_stack([h,calc,calc+fraction*(mates-calc),np.ones(len(h))]),cell)
        self.assertEqual(screen(.16)[0]['matrix'],[0,1,0,1,0,0,0,0,1])
        self.assertEqual(screen(0),[])
        self.assertEqual(screen(.16,12),[])
        self.assertEqual(screen(np.where(h[:,0]**2+h[:,1]**2<50,.2,0)),[])

    def test_fraction_requires_real_uncertainty(self):
        with TemporaryDirectory() as tmp:
            d=Path(tmp)
            for val in ('0.002 0.01','1.2 0.01','0.12 0.0'):
                (d/'model.lst').write_text(' 2 '+val+' 0.0 BASF 1\n')
                with self.assertRaises(ValueError):
                    scalar(d,'BASF',1)
            (d/'model.lst').write_text('2 0.127 0.002 0.0 BASF 1\n')
            self.assertEqual(scalar(d,'BASF',1)['su'],.002)
            with self.assertRaises(ValueError):
                scalar(d,'FVAR',2)

    def test_equivalent_terminal_carbons_can_be_permuted(self):
        x=np.array([[0,1,3],[2,2,2],[0,0,0],[1,0,0],[1,1,0],
                    [1,1,2],[1,2,-.2],[2,0,1]],dtype=float)
        y=x.copy()+[1,2,3]
        y[[5,6]]=y[[6,5]]
        keys=list('abcdefgh')
        adj={k:set() for k in keys}
        for i,j in ['ab','bc','cd','de','ef','eg','eh','dh']:
            adj[i].add(j)
            adj[j].add(i)
        names,aligned=align_methyls(x,y,keys,keys,adj)
        self.assertEqual(names[5:7],['g','f'])
        self.assertTrue(np.allclose(aligned,x[2:]))
        with self.assertRaises(ValueError):
            align_methyls(x,y*[-1,1,1],keys,keys,adj)

    def test_rotation_keeps_hand_and_metric(self):
        tetra=np.array([[0.,0,0],[1.,0,0],[0,1.,0],[0,0,1.]])
        turned=rotate(tetra,tetra[0],tetra[1],np.pi/3)
        self.assertAlmostEqual(np.linalg.det(turned[1:]),1)
        self.assertTrue(np.allclose(turned[:2],tetra[:2]))
        self.assertAlmostEqual(np.linalg.norm(turned[1]-turned[2]),2**.5)

    def test_no_rank_for_inversion_strain_or_npd(self):
        m=dict(inverted=[],cc_min=1.52,cc_max=1.59,max_deviation=.04)
        self.assertTrue(acceptable([m,m]))
        for fail in [dict(inverted=['C1']),dict(cc_max=1.7),dict(max_deviation=.15)]:
            self.assertFalse(acceptable([m,dict(m,**fail)]))
        metrics=dict(unique=100,NPD_atoms=0,isotropic_nonH_atoms=0,last_abs_max_shift_esd=.001,
                     R1_observed=.04,wR2=.1,GooF=1.)
        row=dict(metrics=metrics,flags=[],occupancy_ok=True,dmin=-.2,dmax=.2)
        self.assertTrue(valid(row,metrics))
        for fail in [dict(unique=98),dict(NPD_atoms=1),dict(last_abs_max_shift_esd=.05),dict(GooF=float('nan'))]:
            self.assertFalse(valid(dict(row,metrics=dict(metrics,**fail)),metrics))
        self.assertFalse(valid(dict(row,occupancy_ok=False),metrics))

    def test_two_absolute_structure_estimates_must_agree(self):
        with TemporaryDirectory() as tmp:
            d=Path(tmp)
            (d/'model.lst').write_text('Flack x =  0.006(12) by classical fit')
            block=gemmi.cif.read_string("data_y\n_space_group_name_H-M_alt 'P 21'\n"
                "_refine_ls_abs_structure_details 'using 1200 quotients'\n_refine_ls_abs_structure_Flack 0.010(8)\n").sole_block()
            self.assertEqual(measured_hand(block,d)['method'],'ad')
            for value in ('0.1(4)','0.27(2)','?'):
                block.set_pair('_refine_ls_abs_structure_Flack',value)
                self.assertIsNone(measured_hand(block,d))
