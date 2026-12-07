import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import crystal_autorun as ar
import supplied_structure as supplied
import sample_metadata
from graph_components import two_formula_units
from graph_assignment import enumerate_assignments, LIGHT


class SuppliedStructureTests(unittest.TestCase):
    def test_two_units_are_a_hypothesis_for_observed_sites(self):
        graph={"allow_equivalent_formula_units":True,"atoms":[{"id":"c","element":"C","formal_charge":0,"hydrogens":3},
               {"id":"f","element":"F","formal_charge":0,"hydrogens":0}],"bonds":[["c","f",1]]}
        sites=[{"label":s,"element":s[0]} for s in ("C1","F1","C2","F2")]
        neighbors={"C1":{"F1"},"F1":{"C1"},"C2":{"F2"},"F2":{"C2"}}
        expanded=two_formula_units(graph,sites,neighbors,LIGHT)
        self.assertEqual(len(graph["atoms"]),2)
        self.assertEqual(len(expanded["atoms"]),4)
        proposal=enumerate_assignments(expanded,sites,neighbors,{})
        self.assertEqual(proposal["status"],"candidates_ready")
        self.assertEqual(set(proposal["candidates"][0]["original_mapping"].values()),set(neighbors))
        self.assertIsNone(two_formula_units({**graph,"allow_equivalent_formula_units":False},sites,neighbors,LIGHT))
        self.assertIsNone(two_formula_units(graph,sites,{k:set() for k in neighbors},LIGHT))
        self.assertIsNone(two_formula_units(graph,[*sites[:3],dict(sites[-1],element="Cl")],neighbors,LIGHT))
        self.assertIsNone(two_formula_units(graph,sites[:3],neighbors,LIGHT))
        graph['atoms'][1]['element']='Br'
        for site in (sites[1],sites[3]):site['element']='BR'
        self.assertIsNotNone(two_formula_units(graph,sites,neighbors,LIGHT))

    def test_paired_temperature_early_preserves_uncertainty_and_identity(self):
        meta={}
        fields={"_diffrn_ambient_temperature":"110(2)"}
        with patch.object(sample_metadata,"paired_fields",return_value=(fields,{"case_id":"anon"})):
            sample_metadata.initial_temperature(meta,{},"sample","raw.hkl")
        self.assertEqual(meta["temperature_K"],110)
        self.assertEqual(meta["temperature_token"],"110(2)")
        self.assertEqual(meta["diffraction_temperature_source"]["case_id"],"anon")

    def test_no_use_of_cell_temperature_or_suppressed_inputs(self):
        meta={}
        with patch.object(sample_metadata,"paired_fields",side_effect=AssertionError("out of scope")):
            sample_metadata.initial_temperature(meta,{},None,"raw.hkl")
        with patch.object(sample_metadata,"paired_fields",return_value=({"_cell_measurement_temperature":"110"},{})):
            sample_metadata.initial_temperature(meta,{},"sample","raw.hkl")
        self.assertNotIn("temperature_K",meta)

    def test_conflicting_temperatures_and_scope_flag(self):
        with patch.object(sample_metadata,"paired_fields",return_value=({"_diffrn_ambient_temperature":"110(2)"},{})):
            with self.assertRaisesRegex(ValueError,"Conflicting"):
                sample_metadata.initial_temperature({},{"cif_fields":{"_diffrn_ambient_temperature":120}},"sample","raw.hkl")
            with self.assertRaisesRegex(ValueError,"P4P temperature conflict"):
                sample_metadata.initial_temperature({"temperature_K":300},{},"sample","raw.hkl")
        self.profile.write_text(json.dumps({"python":"python"}))
        state={"options":dict(self.cfg,use_sample_metadata=False,prior_conversation_exposure=False)}
        self.assertIn("--no-sample-metadata",ar.arguments(self.directory,state,"solve"))

    def setUp(self):
        tmp=tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.directory=Path(tmp.name)
        self.raw=self.directory/"raw"
        self.raw.mkdir()
        self.profile=self.directory/"profile.json"
        self.profile.write_text("{}")
        self.cfg={"data_dir":str(self.raw),"profile":str(self.profile),"elements":["C","H","O"]}

    def run_create(self,extra):
        job=self.directory/"job.json"
        job.write_text(json.dumps({**self.cfg,**extra}))
        return ar.create(job,self.directory/"work")

    def test_text_from_intake_reaches_existing_matcher(self):
        intake=self.directory/"intake.json"
        intake.write_text(json.dumps({"questionnaire_completed":True,"data":{**self.cfg,"smiles":"CO"}}))
        result={"status":"prepared","graph":{"source":"user-supplied","atoms":[],"bonds":[]}}
        with patch.object(supplied,"prepare",return_value=result) as converter:
            root,state=self.run_create({"intake_state":str(intake)})
        converter.assert_called_once_with("CO",self.cfg["elements"],{})
        self.assertEqual(state["supplied_structure"]["source"],"intake_state.data.smiles")
        self.assertEqual(Path(state["options"]["graph"]),root/"inputs/graph.json")
        ar.verify(root,state)
        (root/"inputs/graph.json").write_text("{}")
        with self.assertRaisesRegex(ValueError,"Frozen input changed"):ar.verify(root,state)

    def test_only_named_file_is_read_and_unavailable_prior_does_not_abort_setup(self):
        selected=self.raw/"supplied.smi"
        selected.write_text("CO")
        (self.raw/"other.smi").write_text("CC")
        with patch.object(supplied,"prepare",return_value={"status":"needs_review","reason":"Missing runtime"}) as converter:
            _,state=self.run_create({"smiles_file":str(selected)})
        converter.assert_called_once_with("CO",self.cfg["elements"],{})
        self.assertNotIn("graph",state["options"])
        self.assertEqual(state["supplied_structure"]["reason"],"Missing runtime")
        self.assertEqual(state["status"],"ready")

    def test_no_implicit_discovery(self):
        (self.raw/"expected.smi").write_text("CC")
        with patch.object(supplied,"prepare",side_effect=AssertionError("unexpected structure lookup")):
            _,state=self.run_create({})
        self.assertNotIn("supplied_structure",state)

    def test_reject_ambiguous_and_wrong_input_types(self):
        with self.assertRaisesRegex(ValueError,"one expected structure"):
            self.run_create({"smiles":"C","graph":"graph.json"})
        with self.assertRaisesRegex(ValueError,"SMILES text"):
            self.run_create({"smiles":["C"]})

    def test_invalid_text_encoding_retains_reflection_route(self):
        path=self.raw/"bad.smi"
        path.write_bytes(b"\xff\xff\x00")
        _,state=self.run_create({"smiles_file":str(path)})
        self.assertIn("UTF-8",state["supplied_structure"]["reason"])
        self.assertNotIn("graph",state["options"])
