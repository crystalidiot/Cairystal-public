import hashlib
import json
from pathlib import Path
import tempfile
import unittest

import gemmi
from pipeline_intake import discover
from json_cell import load_record
from residual_route import screen,decide


class CellInput(unittest.TestCase):
    def setUp(self):
        self.record={'cell':[10,11,12,90,95,90],'wavelength_angstrom':.71,'reflections':{'file':'data.hkl','sha256':'a'*64}}

    def load(self):
        return load_record(json.dumps(self.record).encode(),'data.hkl','a'*64)

    def test_species_without_stoichiometry_or_uncertainties(self):
        self.record['elements']=['C','O']
        self.assertNotIn('cell_su',self.load())
        self.assertNotIn('bravais',self.load())

    def test_wrong_hash(self):
        self.record['reflections']['sha256']='b'*64
        with self.assertRaisesRegex(ValueError,'hash'):self.load()

    def test_invalid_cell(self):
        self.record['cell']=[10,10,10,5,5,150]
        with self.assertRaises(ValueError):self.load()

    def test_conflicting_wavelength(self):
        self.record['experimental_metadata']={'_diffrn_radiation_wavelength':'1.5'}
        with self.assertRaisesRegex(ValueError,'wavelength'):self.load()

    def test_discovery_paired_or_explicit(self):
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp)
            for name in ('data.hkl','other.hkl'):(p/name).write_text('')
            (p/'input.json').write_text(json.dumps(self.record))
            self.assertEqual(discover(p)[0]['hkl'].name,'data.hkl')
            (p/'input.json').write_text('{}')
            with self.assertRaises(ValueError):discover(p)
            (p/'data.p4p').write_text('')
            self.assertIn('p4p',discover(p)[0])


class PostHost(unittest.TestCase):
    def test_periodic_nearest_and_mixed(self):
        atom={'label':'C3','element':'C','xyz':[0,0,0],'Ueq':.19,'non_positive_definite':False,
              'principal_rms_axis_ratio':2.2,'occupancy':1}
        peaks=[{'label':'Q1','xyz':[.91,0,0],'height':1},{'label':'Q2','xyz':[.5,.3,.3],'height':.7}]
        data=screen(gemmi.UnitCell(10,10,10,90,90,90),[gemmi.Op('x,y,z')],[atom],peaks,[{'code':'601'}])
        self.assertAlmostEqual(data['regions']['local'][0]['distance_A'],.90)
        self.assertEqual(decide(data,{})['route'],'review_host')
        facts={'host_supported':True,'basis':'observed connectivity','separate_diffuse_solvent_region':True}
        self.assertEqual(decide(data,facts)['route'],'local_disorder')
        facts['host_disorder_resolved']=True
        self.assertEqual(decide(data,facts)['route'],'squeeze_comparison')
        facts['explicit_solvent_supported']=True
        self.assertEqual(decide(data,facts)['route'],'inspect_guest_density')

    def test_void_alone(self):
        data={'regions':{'local':[],'heavy_atom':[],'remote':[]},'void_alert':True}
        self.assertEqual(decide(data,{'host_supported':True,'basis':'host checked'})['route'],'inspect_guest_density')
