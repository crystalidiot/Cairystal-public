"""Run an explicitly prepared SHELX candidate in a new directory; never repair it automatically."""
import argparse, json, re, shutil, sys
from copy import deepcopy
from pathlib import Path
from crystal_runtime import regular,new_directory,sha,write_json,run_command,check_stem,check_instructions,utc_now


# One tiny format report for the current reflection file. Never cache a model
# or raw diffraction bytes. Every native stage hashes its own working copy.
_last_hkl_check = None


def staged_hkl_check(source, working, expected_digest):
    from inspect_case import reflection_stats
    global _last_hkl_check
    key = (source.resolve(), expected_digest)
    previous = _last_hkl_check
    if previous is not None and previous[0] == key:
        if sha(working) != expected_digest:
            raise ValueError('Staged HKL differs from the recorded input')
        return deepcopy(previous[1]), True
    stats = reflection_stats(working)
    if stats['sha256'].lower() != expected_digest:
        raise ValueError('Staged HKL differs from the recorded input')
    _last_hkl_check = (key, deepcopy(stats))
    return stats, False

def run(args):
    executable=regular(args.executable);ins=regular(args.ins);hkl=regular(args.hkl);stem=check_stem(args.stem)
    if executable.stem.lower() not in {'shelxl','shelxt','shelxd'}:raise ValueError('Only explicitly supplied SHELXL/SHELXT/SHELXD executables supported')
    fab=regular(args.fab) if getattr(args,'fab',None) else None
    hashes={str(p):sha(p) for p in [ins,hkl,executable]+([fab] if fab else [])};out=new_directory(args.output)
    record={'started_at':utc_now(),'reason':args.reason,'inputs':hashes,'model_changes_automatic':False}
    write_json(out/'attempt.json',record)
    try:
        from shelx_input_preflight import prepare_native_input,validate_native_input,restore_zerr,zerr_card
        original=ins.read_bytes()
        text,format_changes=prepare_native_input(original.decode('latin1'))
        lines=check_instructions(text)
        parent=getattr(args,'parent_res',None)
        if executable.stem.lower()=='shelxl' and (parent or any(r[0].upper()=='ACTA' for r in lines)) and not zerr_card(lines):
            if not parent:
                raise ValueError('Missing ZERR for SHELXL ACTA. Supply --parent-res from the current model with its same-stem HKL; retain known Z even when cell uncertainties are unknown.')
            parent=regular(parent)
            parent_hkl=regular(parent.with_suffix('.hkl'))
            hashes.update({str(parent):sha(parent),str(parent_hkl):sha(parent_hkl)})
            if hashes[str(parent_hkl)] != hashes[str(hkl)]:
                raise ValueError('Parent ZERR belongs to different reflections')
            text=restore_zerr(text,parent.read_text('latin1'))
            lines=check_instructions(text)
            format_changes['restored_zerr']={'card':zerr_card(lines),'parent':str(parent),'sha256':sha(parent)}
        masked=any(r[0].upper()=='ABIN' for r in lines)
        if masked != bool(fab):raise ValueError('Active ABIN requires an explicit paired --fab; unmasked models cannot consume FAB')
        if fab:
            if executable.stem.lower()!='shelxl':raise ValueError('ABIN/FAB is a refinement input, not a solution input')
            from squeeze_bundle import parse_fab
            parse_fab(fab.read_text('latin1'))
        record['input_preflight']=validate_native_input(text)
        working_hkl=out/f'{stem}.hkl'
        shutil.copy2(hkl,working_hkl)
        record['hkl_preflight'],record['hkl_format_reused']=staged_hkl_check(hkl,working_hkl,hashes[str(hkl)])
        # Most files start with a reflection. Read the full stream for prefix
        # normalization only if the first probe cannot exclude an empty record.
        with working_hkl.open('rb') as stream:
            prefix=stream.read(32).lstrip(b' \t\v\f')
        leading=0
        if not prefix or prefix[:1] in (b'\r',b'\n'):
            raw=working_hkl.read_bytes()
            lines=raw.splitlines(keepends=True)
            while leading<len(lines) and not lines[leading].strip():leading+=1
        if leading:
            # SHELX may interpret a leading empty record as end-of-data. Do not
            # touch observations, internal records or the original input file.
            derived=b''.join(lines[leading:])
            (out/'original_input.hkl').write_bytes(raw);working_hkl.write_bytes(derived)
            from inspect_case import reflection_stats
            checked=reflection_stats(working_hkl)
            if not checked['standard_layout_recognized'] or checked.get('routine_hkl4_issue'):raise ValueError('Blank-prefix removal did not produce an unambiguous HKLF 4 stream')
            record['derived_hkl']={'reason':'SHELX leading-empty-record compatibility','leading_blank_records_removed':leading,'source_sha256':hashes[str(hkl)],'working_sha256':sha(working_hkl),'reflections_omitted':0,'reflection_count':checked['standard_record_count']}
            record['hkl_preflight_after_normalization']=checked
        elif not record['hkl_preflight']['standard_layout_recognized']:raise ValueError('Unrecognized HKLF 4 layout; original reflections preserved')
        working_ins=out/f'{stem}.ins'
        working_ins.write_bytes(text.encode('latin1'))
        if working_ins.read_bytes()!=original:
            record['derived_ins']=dict(format_changes,source_sha256=hashes[str(ins)],working_sha256=sha(working_ins))
        if fab:shutil.copy2(fab,out/f'{stem}.fab')
        command=[executable,stem]
        if getattr(args,'threads',None) is not None or getattr(args,'matrix_parameters',None) is not None:
            if executable.stem.lower()!='shelxl':raise ValueError('Resource overrides on this entry are for SHELXL only')
            if getattr(args,'threads',None) is not None:command.append('-t'+str(args.threads))
            if getattr(args,'matrix_parameters',None) is not None:command.append('-b'+str(args.matrix_parameters))
        record.update(run_command(command,out,out/'process.log',args.timeout))
        if executable.stem.lower()=='shelxl':
            from refinement_gate import assess
            record['gate']=assess(out,stem)
            if record['gate']['execution_complete'] and not any(r[0].upper()=='TEMP' for r in check_instructions(text)):
                cif=out/f'{stem}.cif'
                if cif.is_file():
                    from temperature_consistency import clear_native_defaults
                    record['temperature_without_measurement']=clear_native_defaults(cif)
        else:
            record['candidate_outputs']=[p.name for p in out.glob(stem+'*.res') if p.stat().st_size>0]
        record['inputs_unchanged']=all(sha(p)==h for p,h in hashes.items())
        record['outputs']={p.name:sha(p) for p in out.iterdir() if p.is_file() and p.name!='attempt.json'}
        record['success']=bool(record['returncode']==0 and record['process_state']=='finished' and record['inputs_unchanged'] and record.get('gate',{}).get('execution_complete',True))
        if executable.stem.lower()!='shelxl' and not record['candidate_outputs']:record['success']=False
        if not record['success'] and executable.stem.lower()=='shelxl':
            log=(out/'process.log').read_text('latin1')
            native=[line.strip() for line in log.splitlines() if re.fullmatch(r'\s*\*\*\s+[^*]+\s+\*\*\s*',line)]
            reasons=native or record.get('gate',{}).get('failures',[])
            record['error']=' | '.join(map(str,reasons[:5])) or f"Native stage incomplete ({record['process_state']}, exit {record['returncode']}); see process.log"
        record['scientific_acceptance']='not_established'
    except Exception as exc:
        record['success']=False;record['error']=str(exc)
    record['finished_at']=utc_now();write_json(out/'attempt.json',record)
    print(json.dumps({'output':str(out),'success':record['success'],'full_delivery_complete':False,'completion_entry':'complete_candidate.py after current-model review','elapsed_s':record.get('elapsed_s'),'metrics':record.get('gate',{}).get('metrics'),'review':record.get('gate',{}).get('review_reasons'),'error':record.get('error')},ensure_ascii=False))
    return 0 if record['success'] else 1

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for key in ['executable','ins','hkl','output','reason']:p.add_argument('--'+key,required=True)
    p.add_argument('--fab');p.add_argument('--stem',default='model');p.add_argument('--timeout',type=float,default=600)
    p.add_argument('--threads',type=int);p.add_argument('--matrix-parameters',type=int)
    p.add_argument('--parent-res',help='Explicit source model for restoring a missing ZERR; its paired HKL and setting must agree.')
    sys.exit(run(p.parse_args()))
