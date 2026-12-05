"""Regression checks for stale homepage dates and archive-preserving doc updates."""
import json
from pathlib import Path
import tempfile
import unittest
import release_notes as notes

ROOT=Path(__file__).resolve().parents[1]

class ReleaseNotesTests(unittest.TestCase):
    def setUp(self):
        self.history=json.loads((ROOT/'docs/release_history.json').read_text('utf-8'))
        self.current=notes.release_entry(self.history)

    def test_actual_repository_consistent(self):
        self.assertEqual(notes.check(ROOT)['version'],self.current['release'])

    def test_stale_date_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp)
            for name in ['docs/release_history.json','CHANGELOG.md','Cairystal/CHANGELOG.md','Cairystal/VERSION.json','README.md','README.en.md']:
                p=root/name;p.parent.mkdir(parents=True,exist_ok=True);p.write_bytes((ROOT/name).read_bytes())
            p=root/'README.md';p.write_text(p.read_text('utf-8').replace('（'+self.current['date']+'）','（2000-01-01）'),'utf-8')
            with self.assertRaisesRegex(ValueError,'Homepage release block'):
                notes.check(root)

    def test_new_release_updates_both_homepages(self):
        row=dict(self.current,release='0.3.11-preview',date='2026-12-06',zh='New Chinese notes',en='New English notes')
        for name,lang in [('README.md','zh'),('README.en.md','en')]:
            text=notes.sync_homepage((ROOT/name).read_text('utf-8'),row,lang)
            self.assertIn(notes.homepage_block(row,lang),text)
            self.assertEqual(text,notes.sync_homepage(text,row,lang))

    def test_documentation_does_not_rewrite_bundle_history(self):
        self.assertEqual(notes.render(notes.bundle_history(self.history)),(ROOT/'Cairystal/CHANGELOG.md').read_text('utf-8'))
        included=notes.bundle_history(self.history)['entries']
        self.assertEqual(included, [row for row in self.history['entries'] if row['status']!='documentation'])
        self.assertIn(self.current,included)

    def test_ambiguous_markers_rejected(self):
        for text in ['',notes.END+notes.START,notes.START+notes.START+notes.END]:
            with self.assertRaises(ValueError):notes.sync_homepage(text,self.current,'zh')

    def test_history_retains_versions(self):
        byid={r['id']:r for r in self.history['entries']}
        self.assertEqual(byid['lean_delivery_20261204_01']['release'],'0.3.8-preview')
        self.assertEqual(byid['streamlined_mainline_20261204_01']['release'],'0.3.9-preview')

if __name__=='__main__':unittest.main()
