import math,random,tempfile,unittest
from pathlib import Path
from pipeline_intake import discover
from overlap_pair import assess_pair

class InstrumentExport(unittest.TestCase):
    def make(self,d):
        a,b=d/'same_4.hkl',d/'same_5.hkl'
        rnd=random.Random(688)
        rows=[f'{i:4d}{2:4d}{1:4d}{rnd.randrange(25,500):8.2f}{1:8.2f}' for i in range(1,52)]
        end='   0   0   0    0.00    0.00'
        a.write_text('\n'.join([*rows,end])+'\n')
        b.write_text('\n'.join([*(r+'   1' for r in rows),rows[1]+'  -2',rows[0]+'   1',end])+'\n')
        (d/'same.p4p').touch()
        return a,b
    def test_match_and_wrong_basis(self):
        with tempfile.TemporaryDirectory() as td:
            d=Path(td);a,b=self.make(d)
            paths,_=discover(d,'same')
            self.assertEqual(paths['overlap_hkl'],b)
            self.assertEqual(assess_pair(a,b)['status'],'two_domain_control_available')
            lines=b.read_text().splitlines()
            b.write_text('\n'.join([f'{int(l[:4])+200:4d}'+l[4:] for l in lines[:-1]]+lines[-1:]))
            self.assertEqual(assess_pair(a,b)['status'],'review_pairing')
    def test_unterminated_group(self):
        with tempfile.TemporaryDirectory() as td:
            d=Path(td);a,b=self.make(d);b.write_text(b.read_text().splitlines()[0][:28]+'  -2\n')
            with self.assertRaisesRegex(ValueError,'Unterminated'):assess_pair(a,b)
    def test_json_and_single_files(self):
        with tempfile.TemporaryDirectory() as td:
            d=Path(td);a,b=self.make(d)
            (d/'input.json').write_text('{"reflections":{"file":"same_4.hkl"}}')
            paths,_=discover(d)
            self.assertEqual(set(paths),{'cell_json','hkl'})
            (d/'input.json').unlink();b.unlink()
            with self.assertRaises(ValueError):discover(d)
