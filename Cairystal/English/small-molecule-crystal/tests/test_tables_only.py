from pathlib import Path
import tempfile
import unittest
from docx import Document
from bilingual_report import build_reports,extract,report_value

FIXTURE="""data_model
_chemical_formula_sum 'C2 H4'
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
C1 C 0.1(2) 0.2 0.3
C2 C 0.2 0.3 0.4
H1 H 0.3 0.4 0.5
loop_
_geom_bond_atom_site_label_1
_geom_bond_atom_site_label_2
_geom_bond_distance
_geom_bond_site_symmetry_1
C1 H1 0.98 2_555
C1 C2 1.52(3) .
loop_
_geom_angle_atom_site_label_1
_geom_angle_atom_site_label_2
_geom_angle_atom_site_label_3
_geom_angle
C2 C1 H1 109.5
data_factors
_refln_index_h 1
"""

class TablesOnly(unittest.TestCase):
    def test_cif_display_codes_and_observations(self):
        self.assertEqual(report_value('_diffrn_radiation_type',r'MoK\a',False),'Mo Kα')
        self.assertEqual(report_value('_reflns_threshold_expression',r'I > 2\s(I)',True),'I > 2σ(I)')
        self.assertEqual(report_value('_exptl_crystal_colour','green',True),'绿色')
        self.assertEqual(report_value('_exptl_crystal_colour','pale olive',True),'pale olive')
    def test_two_languages_same_geometry_and_no_narrative(self):
        with tempfile.TemporaryDirectory() as d:
            base=Path(d);cif=base/'data.cif';cif.write_text(FIXTURE)
            data=extract(cif,for_tables=True)
            self.assertEqual(data['bonds'],[['C1 [2_555]','H1','0.98',''],['C1','C2','1.52(3)','']])
            build=build_reports(cif,None,{},base,None)
            docs=[Document(row['path']) for row in build['outputs'].values()]
            for doc in docs:
                self.assertEqual(len(doc.tables),4)
                self.assertEqual(len(doc.paragraphs),4)
                self.assertTrue(all(p.style.name=='Heading 2' for p in doc.paragraphs))
                self.assertEqual(doc.tables[2].rows[1].cells[0].text,'C1 [2_555]')
                self.assertEqual(doc.tables[3].rows[1].cells[3].text,'109.5')
                form=doc.tables[0].rows[1].cells[1]
                self.assertTrue(any(run.text=='2' and run.font.subscript for run in form.paragraphs[0].runs))
            for a,b in zip(docs[0].tables[1:],docs[1].tables[1:]):
                self.assertEqual([[c.text for c in r.cells] for r in a.rows[1:]],[[c.text for c in r.cells] for r in b.rows[1:]])
