"""One content check for already completed deliverables, without scientific reruns."""
import json
from pathlib import Path
from crystal_runtime import sha,check_stem
from pipeline_intake import unlinked

def verified_seal(root,record):
    root=Path(root);folder=unlinked(root/'delivery');stem=check_stem(record.get('stem','model'))
    sealed=record.get('delivery_seal') or {}
    required=[f'{stem}.{ext}' for ext in ('res','hkl','cif','lst','fcf')]+['IUCr_checkCIF.pdf','晶体学报表_中文.docx','Crystallographic_Report_EN.docx']
    if any(n not in sealed for n in required):raise ValueError('Delivery incomplete: required files are not sealed')
    # Legacy completed jobs without a recorded contract receive one full audit.
    # New completed jobs have already bound CIF, official report and Word build.
    if record.get('completion',{}).get('status')!='artifacts_complete':
        from delivery_contract import require
        record['completion']=require(root,stem)
    hashes={}
    for name,digest in sealed.items():
        if Path(name).name!=name or name in {'.','..'}:raise ValueError('Invalid sealed filename')
        p=unlinked(folder/name)
        if not p.is_file() or (name in required and not p.stat().st_size):raise ValueError('Delivery incomplete: '+name)
        if sha(p)!=digest:raise ValueError('Sealed delivery changed: '+name)
        hashes[name]=digest
    sums=unlinked(folder/'SHA256SUMS.json')
    if json.loads(sums.read_text('utf-8'))!=sealed:raise ValueError('Delivery checksum manifest differs')
    hashes[sums.name]=sha(sums)
    return hashes
