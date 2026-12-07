"""Convert one user-supplied SMILES into the expected graph for a fresh diffraction run."""
import hashlib
import json
from pathlib import Path
import subprocess
import sys


def convert(text, elements):
    from rdkit import Chem, rdBase
    from molscribe_local import atom_bond_graph

    smiles = text.strip()
    if not smiles or len(smiles)>16384 or not smiles.isascii() or any(c.isspace() for c in smiles):
        return {"status":"needs_review","reason":"Expected one SMILES string without a title or additional records."}
    params = Chem.SmilesParserParams()
    params.parseName = False
    params.allowCXSMILES = False
    params.removeHs = False
    mol = Chem.MolFromSmiles(smiles, params)
    if mol is None or not mol.GetNumAtoms():
        return {"status":"needs_review","reason":"RDKit could not parse the supplied structure."}
    allowed = {str(e).capitalize() for e in elements}
    # A uniform aromatic order of 1.5 breaks atom-by-atom valence arithmetic
    # for fused rings, pyrrole and furan. Retain the delocalized edges; use
    # an equivalent Kekulé form only for the graph's discrete H/valence rules.
    aromatic_edges = [[f"a{b.GetBeginAtomIdx()+1}",f"a{b.GetEndAtomIdx()+1}"]
                      for b in mol.GetBonds() if b.GetIsAromatic()]
    valence_mol = Chem.Mol(mol)
    if aromatic_edges:
        Chem.Kekulize(valence_mol, clearAromaticFlags=True)
    atoms, bonds, _, issues = atom_bond_graph(valence_mol, allowed)
    if any(c in smiles for c in "@/\\"):
        issues.append("The current graph matcher cannot verify specified stereochemistry.")
    if Chem.GetFormalCharge(mol):
        issues.append("The supplied components have nonzero total charge. Check for missing counterions or a partial structure.")
    if any(a["hydrogens"] for a in atoms) and "H" not in allowed:
        issues.append("The SMILES contains hydrogen outside the supplied element list.")
    report = {"rdkit_version":rdBase.rdkitVersion,"components":len(Chem.GetMolFrags(mol)),
              "canonical_smiles":Chem.MolToSmiles(mol),"source_smiles":smiles}
    if issues:
        return dict(report,status="needs_review",reason=" ".join(dict.fromkeys(issues)))
    graph = {"source":"Current specimen's user-supplied SMILES. RDKit assigns valences and may normalize resonance. Connectivity and protonation are hypotheses for the diffraction model.",
             "smiles":smiles,"hypothesis":True,"allow_equivalent_formula_units":True,"atoms":atoms,"bonds":bonds}
    if aromatic_edges:
        graph["aromatic_edges"] = aromatic_edges
        graph["bond_order_basis"] = "One equivalent Kekule representation for H valence only; it does not establish localized aromatic bond lengths."
    return dict(report,status="prepared",graph=graph)


def prepare(text, elements, profile):
    """Use only the active interpreter or the optional runtime in the machine profile."""
    executable = profile.get("chemistry_python")
    try:
        if not executable or Path(executable).resolve()==Path(sys.executable).resolve():
            return convert(text,elements)
        worker = subprocess.run([executable,"-I","-B","-X","utf8",str(Path(__file__).resolve())],
                                input=json.dumps([text,elements]),capture_output=True,text=True,
                                encoding="utf-8",timeout=30,check=False)
        if worker.returncode:
            return {"status":"needs_review","reason":"Configured chemistry runtime could not run the supplied-SMILES converter."}
        return json.loads(worker.stdout)
    except (ImportError,OSError,ValueError,RuntimeError,subprocess.TimeoutExpired) as exc:
        return {"status":"needs_review","reason":f"SMILES conversion unavailable: {exc}"}


def attach(root, state, cfg, text, origin, capture, write_json):
    folder = root/"chemical_prior"
    folder.mkdir()
    result = prepare(text, cfg["elements"], json.loads(Path(cfg["profile"]).read_text("utf-8-sig")))
    graph = result.pop("graph",None)
    result.update(source=origin,text_sha256=hashlib.sha256(text.encode("utf8")).hexdigest())
    if graph is not None:
        graph_file = folder/"graph.json"
        write_json(graph_file,graph)
        cfg["graph"] = capture(root,state,graph_file,"graph")
        if not (cfg.get("donor_basis") or "").strip():
            cfg["donor_basis"]="N/O hydrogen counts and formal charges follow this specimen's supplied SMILES; verify the proposed protonation and contacts against the refined model."
    write_json(folder/"conversion.json",result)
    state["supplied_structure"]={key:result[key] for key in ("status","source","reason") if key in result}
    state["supplied_structure"]["record"]=str(folder/"conversion.json")


if __name__=="__main__":
    # In isolated mode Python excludes the script directory. Load only the paired skill helper.
    sys.path.insert(0,str(Path(__file__).resolve().parent))
    try:
        result=convert(*json.load(sys.stdin))
    except (ImportError,ValueError,RuntimeError) as exc:
        result={"status":"needs_review","reason":f"SMILES conversion unavailable: {exc}"}
    print(json.dumps(result))
