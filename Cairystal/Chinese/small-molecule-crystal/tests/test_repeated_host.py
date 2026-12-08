"""Synthetic repeat-host controls, including the transition to a solvent comparison."""
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from repeated_host import host_first, single_edge_witnesses
from residual_route import compare


def write_pair(folder, switch=True, second=True, occupancy=1):
    cif="""data_pair
_cell_length_a 40
_cell_length_b 30
_cell_length_c 25
_cell_angle_alpha 90
_cell_angle_beta 90
_cell_angle_gamma 90
_space_group_name_H-M_alt 'P 1'
loop_
_space_group_symop_operation_xyz
'x,y,z'
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
_atom_site_occupancy
"""
    for copy in range(1+int(second)):
        for j in range(8):
            # The first chain crosses a unit cell face at x=1.
            x=((.92 if not copy else .22)+j*1.45/40)%1
            el='N' if switch and copy==1 and j==2 else 'C'
            occ=occupancy if copy else 1
            cif+=f'{el}{copy}{j} {el} {x} {.2+.4*copy} .4 {occ}\n'
    (folder/'model.cif').write_text(cif,encoding='ascii')
    (folder/'model.res').write_text('REM fixture',encoding='ascii')


class RepeatHostTest(unittest.TestCase):
    def setUp(self):
        t=TemporaryDirectory()
        self.addCleanup(t.cleanup)
        self.folder=Path(t.name)

    def test_two_fragments_different_role_crossing_cell_face(self):
        write_pair(self.folder)
        result=host_first(self.folder)
        self.assertEqual(result['status'],'review_before_guest')
        self.assertEqual(result['element_conflicts'][0]['atoms_per_component'],8)
        self.assertFalse(result['model_modified'])

    def test_no_signal_for_single_or_partial_copy(self):
        write_pair(self.folder,second=False)
        self.assertIsNone(host_first(self.folder))
        write_pair(self.folder,occupancy=.50)
        self.assertIsNone(host_first(self.folder))
        write_pair(self.folder,switch=False)
        self.assertEqual(host_first(self.folder)['status'],'consistent_screen')

    def test_early_squeeze_deferral_and_current_basis(self):
        write_pair(self.folder)
        hit=host_first(self.folder)
        note={k:hit[k] for k in ('cif_sha256','res_sha256')}
        trial=compare(self.folder,'model',{'route':'squeeze_comparison'},note,None,None,self.folder/'trial')
        self.assertEqual(trial['status'],'review_before_guest')
        self.assertFalse((self.folder/'trial').exists())
        note['repeated_host_basis']='Independent connectivity and composition support different coformers.'
        (self.folder/'host_review.json').write_text(json.dumps(note),encoding='utf8')
        self.assertEqual(host_first(self.folder)['status'],'reviewed_exceptions')
        (self.folder/'model.res').write_text('REM changed')
        self.assertEqual(host_first(self.folder)['status'],'review_before_guest')

    def test_one_extra_contact(self):
        graph={f'{copy}{i}':set() for copy in 'ab' for i in range(8)}
        lengths={}
        def link(i,j):
            graph[i].add(j)
            graph[j].add(i)
            lengths[tuple(sorted((i,j)))]=1.5
        for copy in 'ab':
            for i in range(7):link(f'{copy}{i}',f'{copy}{i+1}')
        link('a0','a7')
        result=single_edge_witnesses(graph,{k:'C' for k in graph},lengths)
        self.assertEqual(len(result),1)
        # Equivalent cycle edges may all be candidate contacts.
        self.assertEqual(result[0]['length_A'],1.5)
