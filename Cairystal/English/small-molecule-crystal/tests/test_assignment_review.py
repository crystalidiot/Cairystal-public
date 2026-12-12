"""Regressions for repeated molecules, tentative assignments and bounded continuation."""
import tempfile
import unittest
from pathlib import Path
from unittest.mock import Mock, patch

import crystal_autorun as coordinator
from assignment_review import native_signals, site_roles
from crystal_runtime import sha, write_json
from graph_assignment import enumerate_assignments
from scientific_report_rules import matched_inputs, moiety
from staged_graph_trials import continue_unique
from test_convergence_trend import evidence
from test_graph_assignment import fixture, trial


class ModelEvidenceTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)

    def test_expanded_graph_drives_formula_and_rejects_stale_copy(self):
        graph = {'atoms':[dict(id='c',element='C',formal_charge=0,hydrogens=3),
                          dict(id='f',element='F',formal_charge=0,hydrogens=0)],'bonds':[['c','f',1]]}
        expanded = {'atoms':[dict(a,id=prefix+a['id']) for prefix in ('u1_', 'u2_') for a in graph['atoms']],
                    'bonds':[['u1_c','u1_f',1],['u2_c','u2_f',1]]}
        write_json(self.root/'chemical_graph.json',graph)
        write_json(self.root/'effective_graph.json',expanded)
        mapping = self.root/'mapping.json'
        write_json(mapping,dict(u1_c='C1',u1_f='F1',u2_c='C2',u2_f='F2'))
        match = dict(record=str(self.root/'result.json'),mapping_sha256=sha(mapping),
                     effective_graph_sha256=sha(self.root/'effective_graph.json'))
        chosen, _, trace = matched_inputs(match)
        self.assertEqual(moiety(chosen),'2(C H3 F)')
        self.assertEqual(trace['graph_sha256'],match['effective_graph_sha256'])
        write_json(self.root/'effective_graph.json',graph)
        with self.assertRaisesRegex(ValueError,'graph changed'):
            matched_inputs(match)
        write_json(mapping,dict(c='C1',f='F1'))
        with self.assertRaisesRegex(ValueError,'mapping changed'):
            matched_inputs(dict(match,effective_graph_sha256=None))

    def test_stray_graph_ignored_and_duplicate_site_rejected(self):
        graph = fixture()[0]
        write_json(self.root/'chemical_graph.json',graph)
        write_json(self.root/'effective_graph.json',{})
        match = dict(record=str(self.root/'result.json'))
        write_json(self.root/'mapping.json',{a['id']:a['id'].upper() for a in graph['atoms']})
        self.assertEqual(matched_inputs(match)[0],graph)
        write_json(self.root/'mapping.json',{a['id']:'C1' for a in graph['atoms']})
        with self.assertRaisesRegex(ValueError,'exactly once'):
            matched_inputs(match)

    def test_align_disagreements_by_original_site_not_renumbered_labels(self):
        graph, atoms, near, distances = fixture()
        candidates = enumerate_assignments(graph,atoms,near,distances)['candidates']
        sites = site_roles(graph,candidates)
        self.assertEqual(set(sites), {'A7','Q3','X6','M2'})
        self.assertEqual({role[:2] for _, role in sites['A7'].values()}, {('C',3),('O',0)})

    def test_split_peak_and_last_shift_are_distinct_signals(self):
        text = ('Mean shift/esd = 0.2 Maximum = 0.4 for x C2\n'
                'Mean shift/esd = 0.01 Maximum = -0.03 for U22 C3\n'
                ' 0.26 0.07 0.03 C3 may be split into 0 0 0 and 0 1 0\n'
                'Deepest hole -0.54 at -0.1 0.2 0.4 [ 0.42 A from C3 ]\n')
        signal = native_signals(text)
        self.assertEqual(signal['parameter'],'U22 C3')
        self.assertEqual(signal['split_hints'],['C3'])
        self.assertEqual(signal['hole'],dict(e_A3=-.54,distance_A=.42,nearest='C3'))
        self.assertEqual(native_signals('Incomplete listing'),{})

    def test_continue_only_for_consistent_decay_and_unchanged_reflections(self):
        for name in ('before','after'):
            stage = self.root/name
            stage.mkdir()
            (stage/'model.ins').write_text('CELL 0.71073 8 9 10 90 90 90\nL.S. 20\nWGHT 0.1\nHKLF 4\nEND\n')
            (stage/'model.hkl').write_text('same')
        lst = self.root/'before/model.lst'
        def attempt(values, run):
            text, gate = evidence(values)
            gate['metrics'].update(R1_observed=.04,GooF=1.,unique=1200)
            lst.write_text(text)
            return continue_unique(('before','before',gate),run,self.root,self.root/'log.json',[{}])
        run = Mock(return_value=('after','after',trial('t',.04)))
        self.assertEqual(attempt([.07,.06,-.05,.04],run)[1],'before')
        run.assert_not_called()
        with patch('routine_finish.movement_review',return_value={'parameterization_unchanged':True}) as check:
            self.assertEqual(attempt([.07,.06,.05,.04],run)[1],'after')
            check.assert_called_once()
        (self.root/'after/model.hkl').write_text('changed')
        with self.assertRaisesRegex(ValueError,'Observations changed'):
            attempt([.07,.06,.05,.04],run)

    def test_snapshot_rehashes_rewrites_and_rejects_links(self):
        child = self.root/'a'
        child.mkdir()
        file = child/'model.res'
        file.write_text('first')
        before = coordinator.seal(self.root)
        self.assertEqual(before,{'a/model.res':sha(file)})
        file.write_text('other')
        self.assertNotEqual(coordinator.seal(self.root),before)
        with patch('crystal_autorun.os.scandir') as listing:
            link = Mock(name='link',path=str(child))
            link.stat.return_value.st_file_attributes = 1024
            link.stat.return_value.st_mode = 0o040755
            listing.return_value.__enter__.return_value = [link]
            with self.assertRaisesRegex(ValueError,'Linked/junction'):
                coordinator.seal(self.root)
