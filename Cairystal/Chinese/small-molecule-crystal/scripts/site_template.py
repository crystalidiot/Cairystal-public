"""Build an isolated fragment from supplied SMILES. Optional dependency: RDKit."""
import argparse
import json
from pathlib import Path


def build(smiles):
    from rdkit import Chem
    from rdkit.Chem import AllChem, rdMolDescriptors
    molecule = Chem.MolFromSmiles(smiles)
    if molecule is None or len(Chem.GetMolFrags(molecule)) != 1:
        raise ValueError('Supply one connected guest, including its charge and known stereochemistry.')
    molecule = Chem.AddHs(molecule)
    heavy = [a.GetIdx() for a in molecule.GetAtoms() if a.GetAtomicNum()>1]
    if not 2 <= len(heavy) <= 40:
        raise ValueError('Local map fitting supports 2–40 heavy atoms.')
    params = AllChem.ETKDGv3()
    params.randomSeed = 9326
    params.pruneRmsThresh = .35
    ids = list(AllChem.EmbedMultipleConfs(molecule,numConfs=22,params=params))
    if not ids:
        raise ValueError('No valid isolated conformer; use a supplied independent conformer.')
    if AllChem.MMFFHasAllMoleculeParams(molecule):
        AllChem.MMFFOptimizeMoleculeConfs(molecule,numThreads=1)
    elif AllChem.UFFHasAllMoleculeParams(molecule):
        AllChem.UFFOptimizeMoleculeConfs(molecule,numThreads=1)
    mapping = {n:i for i,n in enumerate(heavy)}
    return dict(smiles=smiles,formula=rdMolDescriptors.CalcMolFormula(molecule),
                el=[molecule.GetAtomWithIdx(n).GetSymbol() for n in heavy],
                h=[sum(a.GetAtomicNum()==1 for a in molecule.GetAtomWithIdx(n).GetNeighbors()) for n in heavy],
                edges=[[mapping[b.GetBeginAtomIdx()],mapping[b.GetEndAtomIdx()]] for b in molecule.GetBonds()
                       if b.GetBeginAtomIdx() in mapping and b.GetEndAtomIdx() in mapping],
                conformers=[molecule.GetConformer(n).GetPositions()[heavy].tolist() for n in ids[:6]],
                specified_chirality=any(s!='?' for _,s in Chem.FindMolChiralCenters(molecule,includeUnassigned=True)))


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--smiles',required=True)
    parser.add_argument('--output',required=True,type=Path)
    args=parser.parse_args()
    result=build(args.smiles)
    with args.output.open('x',encoding='utf8') as stream:
        json.dump(result,stream,indent=2)
