import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import gemmi
from crystal_autorun import brief_result
from residual_route import brief_decision, compare, decide, guest_peak_pairs, screen


CELL=gemmi.UnitCell(10,10,10,90,90,90)
OPS=[gemmi.Op('x,y,z'),gemmi.Op('-x,-y,-z')]
HOST={'host_supported':True,'basis':'Current host geometry reviewed','host_disorder_resolved':True}


def peak(label,x,height=1):
    return {'label':label,'height':height,'xyz':[x,0,0]}


class ResidualEvidence(unittest.TestCase):
    def test_exact_void_codes_in_local_and_official_style(self):
        for code in ('601',602,'PLAT602_ALERT_2_A'):
            data=screen(CELL,OPS,[],[],[{'code':code}])
            self.assertTrue(data['void_alert'])
            self.assertEqual(decide(data,HOST)['route'],'inspect_guest_density')
        self.assertFalse(screen(CELL,OPS,[],[],[{'code':'1602'},{'code':'603'}])['void_alert'])

    def test_nearest_symmetry_image_and_no_duplicate_pairs(self):
        peaks=[peak('Q1',.98,4),peak('Q2',.16,2),peak('Q3',.02,1)]
        pairs=guest_peak_pairs(CELL,OPS,peaks,{'Q1','Q2','Q3'})
        by_label={frozenset(p['peaks']):p for p in pairs}
        self.assertNotIn(frozenset(['Q1','Q3']),by_label)
        self.assertEqual(len(pairs),len(by_label))
        pair=by_label[frozenset(['Q1','Q2'])]
        self.assertAlmostEqual(pair['distance_A'],1.4)
        self.assertEqual((pair['partner_symmetry'],pair['translation']),('-x,-y,-z',[1,0,0]))

    def test_missing_chk_and_weak_or_absent_hints(self):
        data=screen(CELL,OPS,[],[peak('Q1',.2,-2)],[],chk_status='missing')
        self.assertEqual(data['local_check_status'],'missing')
        self.assertFalse(data['void_alert'])
        self.assertFalse(data['remote_Q_pairs'])
        self.assertEqual(decide(data,{})['route'],'review_host')

    def test_reviewed_host_and_mixed_signals(self):
        site={'peak':'Q2','height':1.1,'nearest':'C7','distance_A':1.0}
        groups={'local':[site],'remote':[],'heavy_atom':[]}
        data={'regions':groups,'void_alert':False}
        self.assertEqual(decide(data,HOST)['route'],'review_local_density')
        explicit=dict(HOST,explicit_solvent_supported=True)
        self.assertEqual(decide(data,explicit)['route'],'inspect_guest_density')
        self.assertEqual(decide(data,dict(explicit,host_disorder_resolved=False))['route'],'local_disorder')
        groups['heavy_atom']=[dict(site,nearest='Ir2')]
        decision=decide(data,HOST)
        self.assertEqual(decision['route'],'review_heavy_residual')
        self.assertEqual(decision['observations']['local']['count'],1)

    def test_read_only_comparison_creates_no_trial_and_checks_binding(self):
        import hashlib
        with TemporaryDirectory() as tmp:
            folder=Path(tmp);(folder/'m.res').write_bytes(b'current')
            output=folder/'trial'
            bound={'res_sha256':hashlib.sha256(b'current').hexdigest()}
            decision={'route':'inspect_guest_density','next':'inspect current guest'}
            self.assertEqual(compare(folder,'m',decision,bound,None,None,output)['status'],'no_native_comparison')
            with self.assertRaisesRegex(ValueError,'SHA256'):
                compare(folder,'m',decision,{},None,None,output)
            self.assertFalse(output.exists())

    def test_only_matching_handoff_reaches_agent(self):
        data=screen(CELL,OPS,[],[],[{'code':'602'}],chk_status='complete')
        decision=decide(data,HOST)
        decision['source_hashes']={'model.res':'sample fingerprint'}
        summary=brief_decision(decision)
        self.assertEqual(summary['void_codes'],['602'])
        self.assertIn('symmetry',summary['void_note'])
        with TemporaryDirectory() as tmp:
            root=Path(tmp)
            result={'status':'needs_attention','specimen':{'case_id':'current'},'reason':'review','category':'scientific_decision'}
            packet=dict(result,residual_evidence=summary)
            (root/'handoff.json').write_text(json.dumps(packet),'utf8')
            self.assertEqual(brief_result(root,result)['residual_evidence'],summary)
            self.assertNotIn('residual_evidence',brief_result(root,dict(result,reason='different')))
