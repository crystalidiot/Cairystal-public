"""Packaging-only behavior: reuse intact evidence, never erase scientific flags."""
import json,tempfile,unittest
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch
from crystal_runtime import sha,write_json
import customer_delivery as cd
import report_autoqa as qa
from test_customer_delivery import CustomerDeliveryTests

class ExportReuse(CustomerDeliveryTests):
    def test_completed_export_does_not_reparse_reports(self):
        self.record['completion']={'status':'artifacts_complete'};self.save()
        with patch('delivery_contract.require',side_effect=AssertionError('No scientific/report rerun')):
            r=cd.publish(self.root,self.data)
        self.assertEqual(r['official_counts'],{'A':1,'B':2})
        self.assertEqual(r['AB_alerts'],[{'level':'B','code':'234'}])
        self.assertNotEqual(r['scientific_acceptance'],'accepted')
    def test_new_target_keeps_original_and_retry_reuses_copy(self):
        first=cd.publish(self.root,self.data);other=self.base/'second';other.mkdir()
        second=cd.publish(self.root,other);again=cd.publish(self.root,other)
        self.assertEqual(second,again)
        self.assertNotEqual(first['directory'],second['directory'])
        self.assertEqual(first,cd.publish(self.root,self.data))
        self.assertTrue(Path(first['files']['final_cif']).exists())
        self.assertEqual(len(list((self.root/'exports').glob('*.json'))),2)
    def test_one_source_hash_pass(self):
        self.record['completion']={'status':'artifacts_complete'};self.save()
        import delivery_reuse
        with patch.object(delivery_reuse,'sha',wraps=sha) as source_hash:
            cd.publish(self.root,self.data)
        calls=[x.args[0].name for x in source_hash.call_args_list]
        self.assertEqual(len(calls),len(set(calls)))
        self.assertEqual(set(calls),set(self.record['delivery_seal'])|{'SHA256SUMS.json'})
    def test_preverified_modified_source_is_rejected(self):
        self.record['completion']={'status':'artifacts_complete'};self.save()
        (self.source/'model.cif').write_text('modified after validation')
        with self.assertRaisesRegex(ValueError,'Sealed delivery changed'):cd.publish(self.root,self.data)
        self.assertFalse((self.data/'Cairystal').exists())

class ScientificFlagsAreNotLayoutFailures(unittest.TestCase):
    def run_qa(self,layout='automatic_checks_passed',mismatch=False):
        with tempfile.TemporaryDirectory() as td:
            root=Path(td);(root/'delivery').mkdir();(root/'frozen').mkdir();(root/'qa').mkdir()
            for p in [root/'delivery/IUCr_checkCIF.pdf',root/'frozen/model.cif',root/'qa/zh.docx',root/'qa/en.docx',root/'qa/zh.pdf',root/'qa/en.pdf']:p.write_bytes(b'synthetic')
            counts={'A':0,'B':4,'C':1,'G':0}
            write_json(root/'result.json',dict(stem='model',official={'counts':dict(counts,B=3) if mismatch else counts,'cif_sha256':sha(root/'frozen/model.cif')},delivery_seal={'IUCr_checkCIF.pdf':sha(root/'delivery/IUCr_checkCIF.pdf')}))
            write_json(root/'qa/report_build.json',{'same_numeric_tables':True})
            write_json(root/'qa/render_manifest.json',{'jobs':[{'language':lang,'docx':str(root/f'qa/{lang}.docx'),'pdf':str(root/f'qa/{lang}.pdf'),'pdf_sha256':sha(root/f'qa/{lang}.pdf'),'pages':[]} for lang in ['zh','en']]})
            with patch.object(qa,'check_document',return_value={'status':layout,'pages':[],'global_issues':[]}),patch('iucr_validation.parse_official_text',return_value={'counts':counts}),patch('pypdf.PdfReader',return_value=SimpleNamespace(pages=[])):
                return qa.run(root,root/'audit.json')
    def test_ab_is_preserved_without_blocking_diagnostic_delivery(self):
        r=self.run_qa();self.assertEqual(r['status'],'automatic_checks_passed')
        self.assertEqual(r['official_counts']['B'],4);self.assertTrue(r['scientific_review_required'])
        self.assertFalse(r['visual_review_performed']);self.assertEqual(r['scientific_acceptance'],'not_established_by_report_qa')
    def test_layout_error_still_requires_review(self):self.assertEqual(self.run_qa(layout='needs_review')['status'],'needs_review')
    def test_changed_official_counts_are_not_just_scientific_flags(self):self.assertEqual(self.run_qa(mismatch=True)['status'],'needs_review')

if __name__=='__main__':unittest.main()
