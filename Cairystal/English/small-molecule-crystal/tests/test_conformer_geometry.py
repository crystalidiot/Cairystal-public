import copy
from pathlib import Path
import tempfile
import unittest

from initial_model_review import build_review, review, simultaneous_upper_bound
from light_atom_screening import filter_proposals, settings
from test_initial_model_review import packet, write_fixture


class ConformerGeometryTest(unittest.TestCase):
    def make_site(self, groups):
        data = packet()
        centre = data['regions'][0]
        template = centre['neighbors'][0]
        centre['neighbors'] = [dict(template, label='C'+str(i+2), element='C', disorder_assembly=a, disorder_group=g)
                               for i,(a,g) in enumerate(groups)]
        return build_review(data,['C','N'])['sites'][0]

    def test_split_branches_count_once_for_a_shared_anchor(self):
        site = self.make_site([('.', '.'), ('A','1'), ('A','1'), ('A','1'), ('A','2'), ('A','2'), ('A','2')])
        self.assertEqual(len(site['geometric_contacts']),7)
        self.assertEqual(site['alternative_contact_geometry']['simultaneous_upper_bound'],4)
        self.assertNotIn('too_many_close_nonmetal_contacts_review_connectivity',site['flags'])
        self.assertIsNone(site['relative_Ueq'])

    def test_genuine_excess_within_one_branch_remains_visible(self):
        site = self.make_site([('A','1')]*5+[('A','2')]*2)
        self.assertEqual(site['alternative_contact_geometry']['simultaneous_upper_bound'],5)
        self.assertIn('too_many_close_nonmetal_contacts_review_connectivity',site['flags'])

    def test_independent_assemblies_and_symmetry_images_keep_both_contacts(self):
        contact = dict(disorder_assembly='A',disorder_group='1',symmetry='x,y,z',translation=[0,0,0])
        for change in ({'disorder_assembly':'B'}, {'symmetry':'-x,-y,-z'}, {'translation':[0,1,0]}):
            other = dict(contact,disorder_group='2',**change)
            self.assertEqual(simultaneous_upper_bound([contact,other]),2)

    def test_unknown_and_special_position_codes_are_not_used_to_infer_exclusion(self):
        for a,g in [('?', '2'), ('', '2'), ('A','?'), ('A','-1'), ('A','.'), (None,None)]:
            site = self.make_site([('A','1'),(a,g)])
            self.assertNotIn('alternative_contact_geometry',site)

    def test_cif_res_entry_filters_angles_only_within_one_explicit_assembly(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp)
            write_fixture(root)
            res=root/'model.res'
            res.write_text(res.read_text().replace('N1 2','PART 1\nN1 2').replace('O1 3','PART 2\nO1 3').replace('HKLF','PART 0\nHKLF'))
            cif=root/'model.cif'
            source=cif.read_text().replace('_atom_site_occupancy\n','_atom_site_occupancy\n_atom_site_disorder_assembly\n_atom_site_disorder_group\n')
            for assembly,expected in [('A',0),('B',1)]:
                lines=source.splitlines()
                for i,line in enumerate(lines):
                    if line.startswith('C1 '): lines[i]+=' . .'
                    if line.startswith('N1 '): lines[i]+=' A 1'
                    if line.startswith('O1 '): lines[i]+=' '+assembly+' 2'
                cif.write_text('\n'.join(lines)+'\n')
                site=next(s for s in review(root,'model',['C','N','O'])['sites'] if s['label']=='C1')
                self.assertEqual(len(site['geometric_contacts']),2)
                self.assertEqual(len(site['contact_angles_not_bond_orders']),expected)

    def test_light_atom_shortcut_preserves_pending_chemical_comparison(self):
        site = self.make_site([('A','1'),('A','2')])
        site.update(flags=[],Ueq=.05,chemical_context='ordinary_or_unclassified')
        proposals=[{'id':'C1_N','element_changes':{'C1':'N'}}]
        density={'grid_rms':.1,'regions':[{'label':'C1','density_at_atom':0.,'local_max':.05,'local_min':-.05}]}
        detail=[dict(label='C1',adp_type='ANI',non_positive_definite=False,principal_rms_axis_ratio=1.)]
        ordinary=copy.deepcopy(site)
        ordinary.pop('alternative_contact_geometry')
        self.assertEqual(filter_proposals(proposals,{'sites':[ordinary]},density,detail,settings())[0],[])
        selected, report=filter_proposals(proposals,{'sites':[site]},density,detail,settings())
        self.assertEqual(selected,proposals)
        self.assertEqual(report['sites']['C1']['reasons'],['alternative_neighbors_require_conformer_review'])
