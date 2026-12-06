import json
from pathlib import Path
import shutil
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch

import platon_check
from bilingual_report import word_render_error
from crystal_runtime import records
from shelx_input_preflight import prepare_native_input, render_records, validate_native_input


HEADER = 'CELL .71 10 10 10 90 90 90\nLATT -1\nSFAC C H\nUNIT 4 4\n'
ATOM = 'C1 1 .1 .2 .3 11 .04\n'


class NativeRestraintTests(unittest.TestCase):
    def test_sum_is_a_restraint_even_when_first_field_is_integer(self):
        text = HEADER + 'SUMP 0 .002 1 5 1 6 -1 2\n' + ATOM + 'HKLF 4\nEND\n'
        self.assertEqual(validate_native_input(text)['checked_atom_records'], 1)
        with self.assertRaisesRegex(ValueError, 'SFAC index out of range: C1'):
            validate_native_input(text.replace('C1 1', 'C1 9'))

    def test_sum_continuations_and_fixed_point(self):
        fields = ['SUMP', '0', '2E-3'] + ['1.25', '2'] * 24
        rendered = render_records([fields])
        fixed, changes = prepare_native_input(HEADER + 'SUMP 0 2D-3 1 5 1 6 -1 2\nHKLF 4\n')
        self.assertIn('SUMP 0 0.002', fixed)
        self.assertTrue(changes['fixed_numeric_lines'])
        self.assertTrue(all(len(line) <= 80 for line in rendered.splitlines()))
        self.assertEqual(records(HEADER + rendered + 'HKLF 4\n')[-2], ['SUMP', '0', '0.002', *fields[3:]])


class LocalValidationTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        root = Path(temp.name)
        source = root / 'source'
        source.mkdir()
        self.cif = source / 'case.cif'
        self.fcf = source / 'case.fcf'
        self.cif.write_bytes(b'original model')
        self.fcf.write_bytes(b'original factors')
        profile = root / 'profile.json'
        profile.write_text('{}', encoding='utf-8')
        self.out = root / 'out'
        self.args = SimpleNamespace(cif=self.cif, fcf=self.fcf, output=self.out, profile=profile, timeout=10)
        self.enterContext(patch.object(platon_check, 'verify_profile', return_value={'platon': 'local-test'}))

    def test_snapshot_race_does_not_validate_the_wrong_bytes(self):
        original_copy = shutil.copy2
        def changing_copy(src, dest):
            original_copy(src, dest)
            if src == self.cif:
                self.cif.write_bytes(b'revised model')
        with patch.object(platon_check.shutil, 'copy2', side_effect=changing_copy), patch.object(platon_check, 'local_validation') as native:
            result = platon_check.run(self.args)
        native.assert_not_called()
        self.assertEqual(result['status'], 'failed')
        self.assertIn('cif', result['input_changes'])

    def test_both_native_error_and_changed_factor_are_preserved(self):
        def native(*args, **kwargs):
            self.fcf.unlink()
            raise ValueError('native verification timed out')
        with patch.object(platon_check, 'local_validation', side_effect=native):
            result = platon_check.run(self.args)
        self.assertFalse(result['inputs_unchanged'])
        self.assertIn('native verification timed out', result['error'])
        self.assertEqual(set(result['input_changes']), {'fcf'})
        self.assertEqual(result, json.loads((self.out / 'result.json').read_text('utf-8')))

    def test_successful_native_run_followed_by_changed_cif_is_failed(self):
        def native(*args, **kwargs):
            self.cif.write_bytes(b'new model')
            return {'alerts': {'counts': {'A': 2}}, 'state': 'reports_complete'}
        with patch.object(platon_check, 'local_validation', side_effect=native):
            result = platon_check.run(self.args)
        self.assertEqual(result['status'], 'failed')
        self.assertIn('cif', result['input_changes'])
        self.assertFalse(result['inputs_unchanged'])

    def test_cif_only_is_supported(self):
        self.args.fcf = None
        with patch.object(platon_check, 'local_validation', return_value={'alerts': {'counts': {}}, 'state': 'reports_complete'}):
            result = platon_check.run(self.args)
        self.assertTrue(result['inputs_unchanged'])
        self.assertEqual(result['status'], 'local_validation_complete')


class WordDiagnosticsTests(unittest.TestCase):
    def test_permission_timeout_and_other_exit_are_distinct(self):
        with tempfile.TemporaryDirectory() as temp:
            log = Path(temp) / 'renderer.log'
            for body, state, reason in [('HRESULT: 0x80070005','finished','access denied'),
                                        ('','timeout','timed out'), ('other error','finished','exit 5')]:
                with self.subTest(reason=reason):
                    log.write_bytes(body.encode())
                    message = str(word_render_error({'returncode':5,'process_state':state}, log))
                    self.assertIn(reason, message)
                    self.assertIn(str(log), message)


class NativeFactorFailureTests(unittest.TestCase):
    def test_only_closed_native_failure_for_this_job(self):
        from platon_execution import terminal_factor_failure
        reason = 'PROBLEM to Recreate FCF for 400K(Native SHELXL20xy Job Needed)'
        log = '** '+reason+' **\n:: CheckCIF out on :model.chk\n:: CheckVRF out on :model.vrf\n\x00'
        self.assertEqual(terminal_factor_failure(log, 'model'), reason)
        for partial in [log[:-1], log.replace('model.vrf','other.vrf'), log.replace(reason,'warning'),
                        log.replace(':: CheckVRF',':: CheckFCF out on :model.ckf\n:: CheckVRF')]:
            self.assertIsNone(terminal_factor_failure(partial, 'model'))
