from pathlib import Path
import json
import tempfile
import unittest

from crystal_autorun import brief_result


class BriefResultTests(unittest.TestCase):
    def test_missing_validation_stays_unknown_and_stale_packet_is_ignored(self):
        with tempfile.TemporaryDirectory() as temp:
            root=Path(temp)
            row=dict(status='needs_attention', specimen={'hkl_sha256':'current'},
                     reason='check protonation', category='scientific_decision')
            old=dict(row, specimen={'hkl_sha256':'other'}, graph_matching={'record':'old.json'})
            (root/'handoff.json').write_text(json.dumps(old),'utf-8')
            brief=brief_result(root,row)
            self.assertIsNone(brief['local_AB'])
            self.assertIsNone(brief['official_counts'])
            self.assertNotIn('graph_evidence',brief)
            old['specimen']=row['specimen']
            (root/'handoff.json').write_text(json.dumps(old),'utf-8')
            self.assertEqual(brief_result(root,row)['graph_evidence'],'old.json')

    def test_alert_examples_keep_severity_total_and_pointer(self):
        alerts=[dict(level='B',code='241',text=f'C{i}') for i in range(8)]
        alerts.append(dict(level='A',code='360',text='short bond'))
        row=dict(status='local_ready',specimen={},local_validation={'counts':{'A':1,'B':8},'alerts':alerts})
        brief=brief_result(Path('example'),row)
        self.assertEqual(brief['local_AB'],{'A':1,'B':8})
        self.assertEqual(brief['local_alert_count'],9)
        self.assertEqual(len(brief['alert_examples']),6)
        self.assertEqual(brief['alert_examples'][0],['A','360','short bond'])
        self.assertEqual(Path(brief['result']).name,'result.json')
