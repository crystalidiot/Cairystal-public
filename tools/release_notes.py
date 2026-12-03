"""Generate/check the short dated changelog from the append-only release journal."""
import argparse,datetime,json,re
from pathlib import Path

def render(history):
    if history.get('schema')!=1 or not history.get('entries'):raise ValueError('Nonempty schema-1 release journal required')
    seen=set();last=None;lines=['# 更新记录 / Changelog','','日期为功能更新日期；标注“本地更新”的条目在所列发行版首次公开。 / Dates record the change; local updates were first published in the stated release.','']
    for row in history['entries']:
        date=datetime.date.fromisoformat(row['date'])
        if row['id'] in seen:raise ValueError('Duplicate update id')
        seen.add(row['id'])
        if last is not None and date>last:raise ValueError('Newest updates must come first')
        last=date
        if not re.fullmatch(r'\d+\.\d+\.\d+(?:-preview)?',row['release']):raise ValueError('Invalid release version')
        if row['status'] not in {'release','local_first_published_here'}:raise ValueError('Unknown publication status')
        if not all(isinstance(row.get(k),str) and row[k].strip() for k in ['id','zh','en']):raise ValueError('Missing update description')
        marker='；本地更新，首次公开于此版本 / local update first published here' if row['status']=='local_first_published_here' else ''
        lines += [f"## {row['date']} · {row['release']}{marker}",'',row['zh'],'',row['en'],'']
    return '\n'.join(lines)

def check(root):
    root=Path(root);history=json.loads((root/'docs/release_history.json').read_text('utf-8'))
    expected=render(history)
    for p in [root/'CHANGELOG.md',root/'Cairystal/CHANGELOG.md']:
        if p.read_text('utf-8')!=expected:raise ValueError('Changelog not synchronized: '+str(p))
    current=history['entries'][0];version=json.loads((root/'Cairystal/VERSION.json').read_text('utf-8'))
    if version['github_release']!=current['release'] or version['release']!=current['id']:raise ValueError('Bundle/version journal mismatch')
    for lang in ['Chinese','English']:
        info=json.loads((root/'Cairystal'/lang/'small-molecule-crystal/release_info.json').read_text('utf-8'))
        if info.get('distribution_version')!=current['release'] or info['release_id']!=current['id']:raise ValueError('Language package version mismatch')
    downloads=root/'downloads/current.json'
    if downloads.exists():
        d=json.loads(downloads.read_text('utf-8'))
        if d['release_id']!=current['release'] or d['engine_release']!=current['id']:raise ValueError('Download version mismatch')
    return {'status':'release_notes_verified','entries':len(history['entries']),'version':current['release'],'date':current['date']}

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--root',required=True,type=Path);parser.add_argument('--write',action='store_true');a=parser.parse_args()
    if a.write:
        text=render(json.loads((a.root/'docs/release_history.json').read_text('utf-8')))
        for p in [a.root/'CHANGELOG.md',a.root/'Cairystal/CHANGELOG.md']:p.write_text(text,'utf-8')
    print(json.dumps(check(a.root),ensure_ascii=False,indent=2))
