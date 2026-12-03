import copy,json,tempfile,unittest
from pathlib import Path
from model_strategy import known_structure_route,classify

class KnownStructureRoutingTests(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory();self.addCleanup(self.tmp.cleanup);self.root=Path(self.tmp.name)
        self.atoms=[{'label':'C'+str(i+1),'element':'C'} for i in range(3)]
        self.graph={'atoms':[{'id':str(i),'element':'C'} for i in range(6)],'bonds':[[str(i),str((i+1)%6),1.5] for i in range(6)]}
        self.known={'source':'reviewed user 2D ring','connectivity_reviewed':True,'graph':self.graph,'scope':'selected_fragment','model_labels':['C1','C2','C3']}
        self.template={'schema':1,'provenance':'independent ideal hexagon','atoms':self.graph['atoms'],'anchors':[{'id':str(i),'model':'C'+str(i+1)} for i in range(3)]}
    def write_template(self):
        (self.root/'fragment.json').write_text(json.dumps(self.template),'utf-8');self.known['fragment_file']='fragment.json'
    def test_ordinary_molecule_can_use_fragment(self):
        self.write_template();r=known_structure_route(self.atoms,self.known,self.root)
        self.assertEqual(r['route'],'fragment-place');self.assertFalse(r['material_class_gate']);self.assertFalse(r['automatic_model_edit'])
    def test_complete_asu_prefers_match(self):
        k=dict(self.known,scope='whole_asymmetric_unit');k.pop('model_labels')
        r=known_structure_route([{'label':'C'+str(i),'element':'C'} for i in range(6)],k)
        self.assertEqual(r['route'],'match');self.assertFalse(r['fragment_search_needed'])
    def test_complete_subset_does_not_misuse_whole_model_matcher(self):
        k=dict(self.known,model_labels=['C'+str(i+1) for i in range(6)])
        r=known_structure_route([{'label':'C'+str(i+1),'element':'C'} for i in range(8)],k)
        self.assertEqual(r['route'],'native_component_assignment')
    def test_unknown_scope_not_guessed(self):
        self.known.pop('scope')
        with self.assertRaises(ValueError):known_structure_route(self.atoms,self.known)
    def test_unreviewed_image_needs_interpretation(self):
        self.known['connectivity_reviewed']=False
        self.assertEqual(known_structure_route(self.atoms,self.known)['route'],'review_2d_connectivity')
    def test_missing_geometry_is_assistant_step(self):
        r=known_structure_route(self.atoms,self.known)
        self.assertEqual(r['route'],'prepare_rigid_fragment');self.assertEqual(r['owner'],'assistant')
    def test_extra_sites_are_not_deleted(self):
        k=dict(self.known,scope='whole_asymmetric_unit');k.pop('model_labels')
        r=known_structure_route(self.atoms+[{'label':'N'+str(i),'element':'N'} for i in range(4)],k)
        self.assertEqual(r['route'],'review_composition_or_disorder');self.assertFalse(r['automatic_model_edit'])
    def test_template_element_conflict(self):
        self.template['atoms']=copy.deepcopy(self.template['atoms']);self.template['atoms'][0]['element']='N';self.write_template()
        with self.assertRaisesRegex(ValueError,'elements conflict'):known_structure_route(self.atoms,self.known,self.root)
    def test_unknown_selected_anchor(self):
        self.known['model_labels']=['C99']
        with self.assertRaisesRegex(ValueError,'Unknown'):known_structure_route(self.atoms,self.known)
    def test_one_anchor_is_not_enough(self):
        self.template['anchors']=self.template['anchors'][:1];self.write_template()
        self.assertEqual(known_structure_route(self.atoms,self.known,self.root)['route'],'prepare_fragment_anchors')
    def test_metal_presence_does_not_gate_fragment_hint(self):
        for element in ['C','Ti']:
            result=classify({'all_atoms':[{'label':'X1','element':element}],'regions':[]},[element])
            self.assertFalse(result['known_structure_assistance']['material_class_gate'])

if __name__=='__main__':unittest.main()
