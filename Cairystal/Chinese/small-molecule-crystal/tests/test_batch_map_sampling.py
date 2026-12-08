import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import gemmi
import numpy as np

import local_difference_map as maps
import light_atom_screening as screening


class MapSamplingTest(unittest.TestCase):
    def test_cartesian_batch_and_scalar_agree_across_oblique_cell_boundary(self):
        grid = gemmi.FloatGrid(16, 20, 24)
        cell = gemmi.UnitCell(8, 10, 12, 67, 76, 83)
        grid.set_unit_cell(cell)
        grid.array[:] = np.random.default_rng(7).normal(size=grid.shape)
        scalar = type('ScalarGrid', (), {'interpolate_value': staticmethod(grid.interpolate_value)})()
        radius, step = 1.32, .13
        axis = np.arange(-radius, radius + step*.1, step)
        old_offsets = [[x,y,z] for x in axis for y in axis for z in axis if x*x+y*y+z*z <= radius*radius]
        offsets = maps.sphere_offsets(radius, step)
        np.testing.assert_array_equal(offsets, old_offsets)
        args = (cell, 'C1', [1.02, -.03, .97], offsets, radius, step)
        old = maps.sample_region(scalar, *args)
        new = maps.sample_region(grid, *args)
        for key in old:
            if isinstance(old[key], (float, list)):
                np.testing.assert_allclose(new[key], old[key], atol=2e-6, rtol=0, err_msg=key)
            else:
                self.assertEqual(new[key], old[key])

    def test_full_residue_labels_and_ambiguous_or_unknown_selection(self):
        entries = [{'label': v} for v in ('C1_1', 'C1_2', 'F3', 'f3')]
        self.assertEqual(maps.selected_sites(entries,['c1_2']), [('c1_2', entries[1])])
        for label, message in [('C1','missing'), ('F3','ambiguous')]:
            with self.assertRaisesRegex(ValueError, message):
                maps.selected_sites(entries,[label])

    def test_write_failure_can_retry_and_completed_outputs_survive(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            fcf = root/'map.fcf'
            fcf.write_text("""data_fixture
_shelx_refln_list_code 6
_cell_length_a 10
_cell_length_b 10
_cell_length_c 10
_cell_angle_alpha 90
_cell_angle_beta 90
_cell_angle_gamma 90
loop_
_space_group_symop_operation_xyz
x,y,z
-x,-y,-z
loop_
_refln_index_h
_refln_index_k
_refln_index_l
_refln_F_squared_meas
_refln_F_squared_sigma
_refln_F_calc
_refln_phase_calc
1 0 0 9 1 1 0
""")
            block = gemmi.cif.read_file(str(fcf)).sole_block()
            model = (block, gemmi.UnitCell(10,10,10,90,90,90), [], [{'label':'C1','xyz':[0,0,0]}], {})
            args = (fcf, root/'map', fcf, fcf, ['C1'])
            with patch.object(maps,'structure',return_value=model):
                with patch.object(maps,'newjson',side_effect=OSError('simulated full disk')), self.assertRaises(OSError):
                    maps.calculate(*args)
                self.assertEqual(set(root.iterdir()), {fcf})
                result = maps.calculate(*args)
                self.assertTrue((root/'map/difference.ccp4').is_file())
                before = (root/'map/map_summary.json').read_bytes()
                self.assertEqual(result['baseline_res_sha256'], maps.digest(fcf))
                with self.assertRaises(FileExistsError):
                    maps.calculate(*args)
                self.assertEqual((root/'map/map_summary.json').read_bytes(), before)

    def test_sampling_step_with_no_interior_points(self):
        with self.assertRaisesRegex(ValueError,'reduce'):
            maps.sphere_offsets(1,4)

    def test_brief_retains_both_signed_extrema_and_points_to_all_sites(self):
        rows = [{'label':'Ir1','local_min':-3.,'local_max':1.}, {'label':'O2','local_min':-.2,'local_max':2.}]
        short = maps.brief_output('map', {'seconds':.2, 'regions':rows})
        self.assertEqual((short['local_min']['label'],short['local_max']['label'],short['site_count']),('Ir1','O2',2))
        self.assertEqual(Path(short['report']).name,'map_summary.json')
        self.assertIsNone(maps.brief_output('map', {'seconds':0, 'regions':[]})['local_min'])

    def test_aborted_native_export_keeps_all_element_candidates(self):
        proposals = [{'id':'C1_N','element_changes':{'C1':'N'}}]
        block = gemmi.cif.read_string('data_m\n_diffrn_radiation_wavelength 0.71073\n_diffrn_reflns_theta_max 45\n_diffrn_measured_fraction_theta_max 1\n').sole_block()
        model = (block, None, list(gemmi.SpaceGroup('P -1').operations()), [{'label':'C1','element':'C'}], {})
        gate = {'execution_complete':True, 'metrics':{'R1_observed':.03,'last_abs_max_shift_esd':0,'NPD_atoms':0}}
        with tempfile.TemporaryDirectory() as temp:
            base = Path(temp)
            for ext in ('res','hkl','cif'):
                (base/('model.'+ext)).write_text('test')
            failed = {'process_state':'timeout','returncode':1,'log':'process.log'}
            with patch('structure_diagnostics.structure',return_value=model), patch('refinement_gate.assess',return_value=gate), \
                 patch('initial_model_review.review',return_value={'findings':[]}), patch('initial_decisions.occupancy_holds',return_value=[]), \
                 patch.object(screening,'export_map_input',return_value='L.S. 0'), patch.object(screening,'run_command',return_value=failed), \
                 patch.object(maps,'calculate') as calc:
                selected, report = screening.screen(base,proposals,['C','N'],'shelxl',base/'run')
            self.assertEqual(selected,proposals)
            self.assertEqual(report['status'],'fallback_exhaustive')
            self.assertIn('timeout (exit 1)',report['reason'])
            calc.assert_not_called()
