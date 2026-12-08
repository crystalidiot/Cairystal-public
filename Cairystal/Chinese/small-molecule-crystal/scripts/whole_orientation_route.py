"""Use current-run difference density before handing off an unknown organic molecule."""
from pathlib import Path


def review(root, pipeline, stage):
    from crystal_pipeline import bootstrap, checked, read
    pipeline_root = root/'pipeline'
    out = root/('whole_molecule_'+stage)
    try:
        bootstrap(read(pipeline_root/'runtime_profile.json'))
        from whole_orientation_trials import screen, compare
        from guest_paths import WorkingModel
        source = pipeline_root/'session/stages'/stage
        model = WorkingModel(source,'model')
        inputs = screen(model)
        if inputs is None:
            return dict(status='not_applicable',source_stage=stage)
        if out.exists():
            return dict(status='needs_review',source_stage=stage,path=str(out),
                        reason='Previously started comparison already exists. Inspect its progress.')
        software = checked(pipeline_root,pipeline)
        result = compare(source,out,software,'model',model,inputs)
        report=dict(status=result['status'], source_stage=stage, path=str(out/'result.json'),
                    trial_count=len(result['trials']), chemistry_count=len(result['chemistry']),
                    adp_comparisons=len(result['anisotropic']), guidance=result.get('guidance'),model_adopted=False)
        comparison=result.get('review',{})
        if comparison.get('status')=='concordant_placements' and (out/'orientation_guidance.json').is_file():
            guidance=read(out/'orientation_guidance.json')
            for step in guidance['steps']:
                relaxed=step.get('evidence',{}).get('relaxed_model') if isinstance(step.get('evidence'),dict) else None
                if relaxed and (Path(relaxed)/'case.cif').is_file():
                    report['working_review']=dict(cif=str(Path(relaxed)/'case.cif'),res=str(Path(relaxed)/'case.res'),
                        shared_alternatives=guidance.get('shared',[]),unresolved=[s['code'] for s in guidance['steps']],
                        source='same-run concordant placements and restraint sensitivity',model_adopted=False)
                    break
        return report
    except (ValueError, OSError, KeyError, RuntimeError, ImportError) as exc:
        return dict(status='needs_review',source_stage=stage,path=str(out),reason=str(exc))

