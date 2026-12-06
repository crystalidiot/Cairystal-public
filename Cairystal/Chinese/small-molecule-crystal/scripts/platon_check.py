"""Run local validation to completion; return actual reports and native rule versions."""
from pathlib import Path
import argparse,json,shutil,sys,time
from crystal_runtime import regular,new_directory,sha,write_json,local_validation
from pipeline_intake import unlinked,verify_profile

def changed_inputs(inputs):
    changed={}
    for ext,item in inputs.items():
        try:
            digest=sha(regular(unlinked(item['path'])))
        except (OSError,ValueError) as exc:
            changed[ext]={'expected':item['sha256'],'observed':None,'error':str(exc)}
        else:
            if digest!=item['sha256']:
                changed[ext]={'expected':item['sha256'],'observed':digest}
    return changed

def run(a):
    source=regular(unlinked(a.cif));target=unlinked(a.output)
    if target==source.parent or source.parent in target.parents:raise ValueError('Use an independent output directory, outside the input folder')
    profile=json.loads(regular(unlinked(a.profile)).read_text('utf-8-sig'));tools=verify_profile(profile)
    sources={'cif':source}
    if a.fcf:sources['fcf']=regular(unlinked(a.fcf))
    root=new_directory(target);frozen=root/'input';frozen.mkdir();start=time.perf_counter()
    inputs={}
    result={'status':'running','official':False,'scientific_acceptance':'not_established'}
    try:
        for ext,path in sources.items():
            snapshot=frozen/f'model.{ext}'
            shutil.copy2(path,snapshot)
            inputs[ext]={'path':str(path),'sha256':sha(snapshot)}
        write_json(root/'inputs.json',inputs)
        changes=changed_inputs(inputs)
        if changes:
            result['input_changes']=changes
            raise ValueError('Source changed while freezing PLATON inputs: '+', '.join(changes))
        r=local_validation(tools['platon'],frozen,root/'validation','model',a.timeout,allow_embedded=True)
        result.update(status='local_validation_complete',counts=r['alerts']['counts'],versions=r.get('native_versions'),reports={ext:str(root/'validation'/f'model.{ext}') for ext in ['chk','ckf']},process_state=r['state'])
    except Exception as e:result.update(status='failed',error=str(e),logs=str(root/'validation'),reason='Inspect native logs. Empty files or absent external check.def alone do not establish missing rules.')
    changes=result.get('input_changes',{}) or changed_inputs(inputs)
    result['inputs_unchanged']=not changes and len(inputs)==len(sources)
    if changes:
        result.update(status='failed',input_changes=changes)
        result.setdefault('error','Source changed during local validation: '+', '.join(changes))
    result['seconds']=round(time.perf_counter()-start,3);write_json(root/'result.json',result);return result

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for n in ['cif','profile','output']:p.add_argument('--'+n,required=True)
    p.add_argument('--fcf');p.add_argument('--timeout',type=float,default=120);a=p.parse_args()
    r=run(a);print(json.dumps(r,ensure_ascii=False));raise SystemExit(r['status']!='local_validation_complete')
