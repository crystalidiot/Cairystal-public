import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from deliver_ready import deliver_selected


class SelectedDeliveryTests(unittest.TestCase):
    def test_delivery_requires_authorization_before_any_native_call(self):
        with patch('crystal_delivery.run') as send, self.assertRaises(ValueError):
            deliver_selected(Path('.'), {}, {}, authorize=False)
        send.assert_not_called()

    def test_selected_branch_uses_its_validation_and_preserves_receipt_and_viewer(self):
        with tempfile.TemporaryDirectory() as temp:
            root=Path(temp)
            selected=root/'working_omit'/'selected'
            state={'selected':str(selected),'notes':'notes.json','selected_omit':{'selected':True}}
            cfg={'platon':'platon','pdftoppm':'pdftoppm','renderer':'word','include_viewer':True}
            def generated(args):
                self.assertEqual(Path(args.input), selected)
                self.assertEqual(Path(args.local_cache), selected.parent/'local_validation')
                self.assertEqual(args.official_cache, 'existing-receipt')
                self.assertFalse(args.use_sample_metadata)
                out=Path(args.output)
                out.mkdir()
                (out/'result.json').write_text(json.dumps({'status':'ready_to_package',
                    'official':{'counts':{'B':1}},'AB_alerts':['B'],'structure_viewer':'viewer.html'}))
                return 0
            with patch('crystal_delivery.run',side_effect=generated) as send:
                result=deliver_selected(root,state,cfg,authorize=True,official_cache='existing-receipt')
            send.assert_called_once()
            self.assertEqual(result['official_counts'],{'B':1})
            self.assertEqual(result['structure_viewer'],'viewer.html')
