import gzip,hashlib,io,json,tempfile,unittest
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch
import iucr_validation as iv
from crystal_runtime import sha,write_json

REPORT='No syntax errors\nStructure factors have been supplied\n0 ALERT level A =\n0 ALERT level B =\n0 ALERT level C =\n0 ALERT level G ='
class Response(io.BytesIO):
    def __init__(self,body,encoding='identity',length=None):
        super().__init__(body);self.url='https://checkcif.iucr.org/unit/ckf.html';self.status=200
        self.headers={'Content-Encoding':encoding,'Content-Length':str(len(body) if length is None else length)}

class TransportTests(unittest.TestCase):
    def test_gzip_lossless_and_phase_measurements(self):
        decoded=b'FCF-File Validation LIST4\n'*1000;encoded=gzip.compress(decoded);metrics={}
        opener=SimpleNamespace(open=lambda req,timeout:Response(encoded,'gzip'))
        with patch.object(iv.urllib.request,'build_opener',return_value=opener):
            body,_=iv.fetch('https://checkcif.iucr.org/unit/ckf.html',metrics=metrics)
        self.assertEqual(body,decoded);self.assertEqual(metrics['wire_bytes'],len(encoded));self.assertEqual(metrics['decoded_bytes'],len(decoded))
        self.assertIn('response_headers_s',metrics);self.assertIn('body_read_s',metrics)
    def test_identity_response_is_supported(self):
        opener=SimpleNamespace(open=lambda req,timeout:Response(b'plain'))
        with patch.object(iv.urllib.request,'build_opener',return_value=opener):self.assertEqual(iv.fetch('https://checkcif.iucr.org/x')[0],b'plain')
    def test_truncated_identity_rejected(self):
        opener=SimpleNamespace(open=lambda req,timeout:Response(b'partial',length=500))
        with patch.object(iv.urllib.request,'build_opener',return_value=opener),self.assertRaises(OSError):iv.fetch('https://checkcif.iucr.org/x')
    def test_gzip_decoded_limit(self):
        opener=SimpleNamespace(open=lambda req,timeout:Response(gzip.compress(b'x'*5000),'gzip'))
        with patch.object(iv.urllib.request,'build_opener',return_value=opener),self.assertRaisesRegex(ValueError,'decoded'):iv.fetch('https://checkcif.iucr.org/x',limit=1000)
    def test_wire_limit(self):
        opener=SimpleNamespace(open=lambda req,timeout:Response(b'x'*5000))
        with patch.object(iv.urllib.request,'build_opener',return_value=opener),self.assertRaisesRegex(ValueError,'wire'):iv.fetch('https://checkcif.iucr.org/x',limit=1000)
    def test_corrupt_gzip_rejected(self):
        opener=SimpleNamespace(open=lambda req,timeout:Response(gzip.compress(b'payload')[:-4],'gzip'))
        with patch.object(iv.urllib.request,'build_opener',return_value=opener),self.assertRaises((EOFError,OSError)):iv.fetch('https://checkcif.iucr.org/x')
    def test_headers_preserve_content_type_and_negotiate_compression(self):
        requests=[]
        def opened(req,timeout):requests.append(req);return Response(b'ok')
        with patch.object(iv.urllib.request,'build_opener',return_value=SimpleNamespace(open=opened)):
            iv.fetch('https://checkcif.iucr.org/x',b'cif',{'Content-Type':'chemical/x-cif'})
        self.assertEqual(requests[0].get_header('Accept-encoding'),'gzip');self.assertEqual(requests[0].data,b'cif')

class ResumeTests(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory();self.addCleanup(self.tmp.cleanup);self.p=Path(self.tmp.name)/'source';self.p.mkdir()
        (self.p/'submitted.cif').write_text('data_fixture\n')
        self.rec={'schema':1,'options':iv.OPTIONS,'cif_sha256':sha(self.p/'submitted.cif'),'pdf_url':'https://checkcif.iucr.org/unit/checkcif.pdf','ckf_url':'https://checkcif.iucr.org/unit/ckf.html','state':'reports_available'}
        self.reader=SimpleNamespace(pages=[SimpleNamespace(extract_text=lambda:REPORT)])
    def populate(self):
        with patch.object(iv,'fetch',side_effect=lambda u,**kw:(b'%PDF-stub' if u.endswith('.pdf') else b'FCF-File Validation LIST4',u)),patch('pypdf.PdfReader',return_value=self.reader):
            iv.download_reports(self.p,self.rec)
    def test_second_download_reuses_both_files_without_network(self):
        self.populate()
        with patch.object(iv,'fetch') as network,patch('pypdf.PdfReader',return_value=self.reader):iv.download_reports(self.p,self.rec)
        network.assert_not_called();self.assertTrue(self.rec['download_attempts'][-1]['retained_ckf_reused'])
    def test_completed_validate_same_destination_no_post(self):
        self.populate()
        with patch.object(iv,'fetch') as network,patch('pypdf.PdfReader',return_value=self.reader):iv.validate(self.p/'submitted.cif',self.p,True)
        network.assert_not_called()
    def test_partial_cache_preserved_and_only_missing_detail_downloaded(self):
        self.populate();self.rec['state']='reports_download_failed';self.rec.pop('files');self.rec.pop('downloaded_ckf');(self.p/'ckf.html').unlink();write_json(self.p/'submission.json',self.rec)
        original=(self.p/'submission.json').read_bytes();dest=self.p.parent/'resume'
        with patch.object(iv,'fetch',return_value=(b'FCF-File Validation LIST4',self.rec['ckf_url'])) as network,patch('pypdf.PdfReader',return_value=self.reader):
            result,_=iv.validate(self.p/'submitted.cif',dest,False,cache=self.p,include_detail=True)
        self.assertEqual(network.call_count,1);self.assertEqual(network.call_args.args[0],self.rec['ckf_url']);self.assertEqual(result['state'],'completed')
        self.assertEqual((self.p/'submission.json').read_bytes(),original)
    def test_partial_cache_model_mismatch_no_network(self):
        self.populate();other=self.p.parent/'other.cif';other.write_text('data_other\n')
        with patch.object(iv,'fetch') as network,self.assertRaisesRegex(ValueError,'differs'):iv.validate(other,self.p.parent/'wrong',True,cache=self.p)
        network.assert_not_called()
    def test_corrupt_ckf_never_reused(self):
        self.populate();(self.p/'ckf.html').write_bytes(b'changed')
        with patch.object(iv,'fetch') as network,patch('pypdf.PdfReader',return_value=self.reader),self.assertRaisesRegex(ValueError,'changed'):iv.download_reports(self.p,self.rec)
        network.assert_not_called()
    def test_unknown_post_outcome_cannot_trigger_new_upload(self):
        self.rec.pop('pdf_url');self.rec.pop('ckf_url');self.rec.update(state='failed_or_submission_outcome_unknown',post_may_have_started=True);write_json(self.p/'submission.json',self.rec)
        with patch.object(iv,'fetch') as network,self.assertRaisesRegex(ValueError,'uncertain'):iv.validate(self.p/'submitted.cif',self.p,True)
        network.assert_not_called()
    def test_pdf_only_download_never_fetches_detail(self):
        self.rec['report_policy']='pdf_only';self.rec['ckf_url']=None
        with patch.object(iv,'fetch',return_value=(b'%PDF-stub',self.rec['pdf_url'])) as network,patch('pypdf.PdfReader',return_value=self.reader):
            result,_=iv.download_reports(self.p,self.rec)
            iv.validate_saved(self.p,self.rec['cif_sha256'])
        self.assertEqual(network.call_count,1);self.assertEqual(network.call_args.args[0],self.rec['pdf_url'])
        self.assertEqual(result['state'],'completed');self.assertFalse((self.p/'ckf.html').exists())
        self.assertTrue(result['structure_factors_confirmed_in_pdf'])
    def test_pdf_only_partial_cache_ignores_unneeded_detail_failure(self):
        self.populate();self.rec['state']='reports_download_failed';self.rec.pop('files');self.rec.pop('downloaded_ckf');(self.p/'ckf.html').unlink();write_json(self.p/'submission.json',self.rec)
        with patch.object(iv,'fetch') as network,patch('pypdf.PdfReader',return_value=self.reader):
            result,_=iv.validate(self.p/'submitted.cif',self.p.parent/'pdf_resume',False,cache=self.p)
        network.assert_not_called();self.assertEqual(result['state'],'completed');self.assertEqual(result['report_policy'],'pdf_only')
    def test_pdf_without_structure_factor_confirmation_still_fails(self):
        self.rec['report_policy']='pdf_only';reader=SimpleNamespace(pages=[SimpleNamespace(extract_text=lambda:REPORT.replace('Structure factors have been supplied','CIF only'))])
        with patch.object(iv,'fetch',return_value=(b'%PDF-stub',self.rec['pdf_url'])),patch('pypdf.PdfReader',return_value=reader),self.assertRaisesRegex(ValueError,'structure factors'):
            iv.download_reports(self.p,self.rec)
    def test_pdf_only_receipt_does_not_require_html_link(self):
        parser=iv.ReportLinks('https://checkcif.iucr.org/unit/')
        parser.feed('<a href="checkcif.pdf">PDF</a>')
        self.assertIsNone(parser.pair(require_detail=False)['ckf_url'])
        with self.assertRaises(ValueError):parser.pair(require_detail=True)
    def test_explicit_detail_from_pdf_cache_only_gets_missing_detail(self):
        self.rec['report_policy']='pdf_only'
        self.populate()
        with patch.object(iv,'fetch',return_value=(b'FCF-File Validation LIST4',self.rec['ckf_url'])) as network,patch('pypdf.PdfReader',return_value=self.reader):
            result,_=iv.validate(self.p/'submitted.cif',self.p.parent/'detail',False,cache=self.p,include_detail=True)
        self.assertEqual(network.call_count,1);self.assertEqual(network.call_args.args[0],self.rec['ckf_url'])
        self.assertEqual(result['state'],'completed');self.assertEqual(result['report_policy'],'pdf_and_detail')

if __name__=='__main__':unittest.main()
