"""Write two native Word table documents from the geometry and observations in one CIF."""
from pathlib import Path
import hashlib,json,os,shutil,subprocess,time
from crystal_runtime import sha,write_json,run_command

def normalized_scalars(scalars):
    """Case-insensitive CIF data names; retain data values verbatim.

    Use this lookup view only. The audit dataset retains source tag spelling.
    """
    result={tag.lower():value for tag,value in scalars.items()}
    for tag,alias in [('_space_group_name_h-m_alt','_symmetry_space_group_name_h-m'),
                      ('_space_group_crystal_system','_symmetry_cell_setting'),
                      ('_space_group_it_number','_symmetry_int_tables_number')]:
        if not result.get(tag) and result.get(alias):result[tag]=result[alias]
    return result

def extract(cif, *, for_tables=False):
    import gemmi
    doc=gemmi.cif.read_file(str(cif))
    if for_tables:
        models=[block for block in doc if block.find_loop('_atom_site_fract_x')]
        if len(models)!=1:raise ValueError('Expected exactly one structural data block with atomic coordinates')
        b=models[0]
    else:
        b=doc.sole_block()
    def value(tag):
        v=b.find_value(tag)
        return None if not v or v in {'?','.'} else gemmi.cif.as_string(v)
    def rows(tags):
        def token(raw):return raw if raw in ('?','.') else gemmi.cif.as_string(raw)
        return [[token(r[i]) if r.has(i) else '' for i in range(len(tags))] for r in b.find(tags)]
    scalars={item.pair[0]:value(item.pair[0]) for item in b if item.pair and not item.pair[0].lower().startswith('_shelx')}
    atoms=rows(['_atom_site_label','_atom_site_type_symbol','_atom_site_fract_x','_atom_site_fract_y','_atom_site_fract_z','_atom_site_U_iso_or_equiv','_atom_site_occupancy','_atom_site_adp_type'])
    if not atoms and for_tables:
        atoms=rows(['_atom_site_label','?_atom_site_type_symbol','_atom_site_fract_x','_atom_site_fract_y','_atom_site_fract_z','?_atom_site_U_iso_or_equiv','?_atom_site_occupancy','?_atom_site_adp_type'])
    if not atoms:raise ValueError('Required atom/coordinate loop absent')
    elements={r[0]:r[1] for r in atoms}
    ani=rows(['_atom_site_aniso_label','_atom_site_aniso_U_11','_atom_site_aniso_U_22','_atom_site_aniso_U_33','_atom_site_aniso_U_23','_atom_site_aniso_U_13','_atom_site_aniso_U_12'])
    expected={r[0] for r in atoms if r[-1].lower()=='uani'}
    tensors={r[0] for r in ani}
    unknown={r[0] for r in atoms if r[-1] in ('','?','.')} if for_tables else set()
    if not expected<=tensors<=expected|unknown:raise ValueError('ANI site/tensor rows differ; do not invent tensors for ISO sites')
    bonds=rows(['_geom_bond_atom_site_label_1','_geom_bond_atom_site_label_2','_geom_bond_distance','?_geom_bond_site_symmetry_2','?_geom_bond_site_symmetry_1'])
    angles=rows(['_geom_angle_atom_site_label_1','_geom_angle_atom_site_label_2','_geom_angle_atom_site_label_3','_geom_angle','?_geom_angle_site_symmetry_1','?_geom_angle_site_symmetry_3','?_geom_angle_site_symmetry_2'])
    hb=rows(['_geom_hbond_atom_site_label_D','_geom_hbond_atom_site_label_H','_geom_hbond_atom_site_label_A','_geom_hbond_distance_DH','_geom_hbond_distance_HA','_geom_hbond_distance_DA','_geom_hbond_angle_DHA','?_geom_hbond_site_symmetry_A','?_geom_hbond_site_symmetry_D','?_geom_hbond_site_symmetry_H'])
    sym=rows(['_space_group_symop_id','_space_group_symop_operation_xyz']) or rows(['_symmetry_equiv_pos_site_id','_symmetry_equiv_pos_as_xyz'])
    if not sym:
        ops=list(b.find_values('_space_group_symop_operation_xyz')) or list(b.find_values('_symmetry_equiv_pos_as_xyz'))
        # SHELXL exports ordered operations without an explicit ID column.
        if value('_audit_creation_method') and value('_audit_creation_method').startswith('SHELXL'):
            sym=[[str(i+1),gemmi.cif.as_string(op)] for i,op in enumerate(ops)]
    if not sym and not for_tables:raise ValueError('Unambiguous symmetry operation IDs required for report geometry codes')
    def site(label,code):
        return label+' ['+code+']' if for_tables and code not in ('','.') else label
    return {'cif_sha256':sha(cif),'scalars':scalars,'atoms':atoms,'ani':ani,
        'bonds':[[site(a,s1),b,d,s2] for a,b,d,s2,s1 in bonds if for_tables or all(elements.get(x) not in {'H','D'} for x in (a,b))],
        'angles':[[a,site(b,s2),c,v,s1,s3] for a,b,c,v,s1,s3,s2 in angles if for_tables or all(elements.get(x) not in {'H','D'} for x in (a,b,c))],
        'hbonds':[[site(r[0],r[8])+'–'+site(r[1],r[9])+'···'+r[2],*r[3:8]] for r in hb],'symmetry':sym}

FIELDS=[
 ('化学式','Chemical formula','_chemical_formula_sum'),('式量 / g mol⁻¹','Formula weight / g mol⁻¹','_chemical_formula_weight'),
 ('晶系','Crystal system','_space_group_crystal_system'),('空间群','Space group','_space_group_name_H-M_alt'),
 ('空间群编号','Space group number','_space_group_IT_number'),('温度 / K','Temperature / K','_diffrn_ambient_temperature'),
 ('晶胞测定反射数','Cell measurement reflections','_cell_measurement_reflns_used'),
 ('晶胞测定 θ min / max / °','Cell measurement θ min / max / °',['_cell_measurement_theta_min','_cell_measurement_theta_max']),
 ('吸收校正及透射率 min / max','Absorption correction and transmission min / max',['_exptl_absorpt_correction_type','_exptl_absorpt_correction_T_min','_exptl_absorpt_correction_T_max']),
 ('颜色 / 外形','Colour / habit',['_exptl_crystal_colour','_exptl_crystal_description']),
 ('尺寸 / mm','Dimensions / mm',['_exptl_crystal_size_max','_exptl_crystal_size_mid','_exptl_crystal_size_min']),
 ('波长 / Å','Wavelength / Å','_diffrn_radiation_wavelength'),
 ('辐射类型','Radiation type','_diffrn_radiation_type'),
 ('h / k / l 下限','h / k / l minimum',['_diffrn_reflns_limit_h_min','_diffrn_reflns_limit_k_min','_diffrn_reflns_limit_l_min']),
 ('h / k / l 上限','h / k / l maximum',['_diffrn_reflns_limit_h_max','_diffrn_reflns_limit_k_max','_diffrn_reflns_limit_l_max']),
 ('观测反射阈值','Observed reflection criterion','_reflns_threshold_expression'),
 ('a / b / c / Å','a / b / c / Å',['_cell_length_a','_cell_length_b','_cell_length_c']),
 ('α / β / γ / °','α / β / γ / °',['_cell_angle_alpha','_cell_angle_beta','_cell_angle_gamma']),
 ('V / Å³；Z','V / Å³; Z',['_cell_volume','_cell_formula_units_Z']),
 ('计算密度 / g cm⁻³','Calculated density / g cm⁻³','_exptl_crystal_density_diffrn'),
 ('μ / mm⁻¹；F000','μ / mm⁻¹; F000',['_exptl_absorpt_coefficient_mu','_exptl_crystal_F_000']),
 ('测量 / 独立 / 观测反射','Measured / unique / observed',['_diffrn_reflns_number','_reflns_number_total','_reflns_number_gt']),
 ('R int；完整度','R int; completeness',['_diffrn_reflns_av_R_equivalents','_diffrn_measured_fraction_theta_max']),
 ('θ min / max / °','θ min / max / °',['_diffrn_reflns_theta_min','_diffrn_reflns_theta_max']),
 ('数据 / 限制 / 参数','Data / restraints / parameters',['_refine_ls_number_reflns','_refine_ls_number_restraints','_refine_ls_number_parameters']),
 ('R1 / wR2 观测数据','R1 / wR2 observed data',['_refine_ls_R_factor_gt','_refine_ls_wR_factor_gt']),
 ('R1 / wR2 全部数据','R1 / wR2 all data',['_refine_ls_R_factor_all','_refine_ls_wR_factor_ref']),
 ('GoF；最大 shift/s.u.','GoF; maximum shift/s.u.',['_refine_ls_goodness_of_fit_ref','_refine_ls_shift/su_max']),
 ('残余密度 max / min / e Å⁻³','Residual density max / min / e Å⁻³',['_refine_diff_density_max','_refine_diff_density_min']),
 ('消光参数','Extinction parameter','_refine_ls_extinction_coef')]

def _table(doc, headers, values, widths, size=9):
    from docx.enum.table import WD_TABLE_ALIGNMENT
    from docx.oxml import OxmlElement
    from docx.oxml.ns import qn
    from docx.shared import Inches
    t=doc.add_table(rows=0,cols=len(headers))
    t.alignment=WD_TABLE_ALIGNMENT.CENTER
    t.autofit=False
    for col,width in zip(t.columns,widths):col.width=Inches(width)
    borders=OxmlElement('w:tblBorders')
    for side in ('top','bottom','insideH'):
        edge=OxmlElement('w:'+side)
        edge.set(qn('w:val'),'single');edge.set(qn('w:sz'),'4')
        edge.set(qn('w:color'),'C8CCD0' if side=='insideH' else '626970')
        borders.append(edge)
    t._tbl.tblPr.append(borders)
    from itertools import chain
    for index,values_row in enumerate(chain([headers],values)):
        row=t.add_row()
        props=row._tr.get_or_add_trPr()
        props.append(OxmlElement('w:cantSplit'))
        if index==0:props.append(OxmlElement('w:tblHeader'))
        for cell,value in zip(row.cells,values_row,strict=True):
            para=cell.paragraphs[0]
            run=para.add_run(str(value))
            if index==0:
                run.bold=True
                para.paragraph_format.keep_with_next=True
    return t


def table_layouts(zh):
    return {
        'atoms': (['原子','元素','x','y','z','Ueq/Uiso (Å²)','占有率','类型'] if zh else ['Atom','El.','x','y','z','Ueq/Uiso (Å²)','Occ.','Type'], [.72,.48,1.10,1.10,1.10,1.30,.75,.65], 9),
        'ani': (['原子' if zh else 'Atom','U11','U22','U33','U23','U13','U12'], [.75,1.075,1.075,1.075,1.075,1.075,1.075], 9),
        'bonds': (['原子1','原子2','距离 / Å','原子2对称码'] if zh else ['Atom 1','Atom 2','Distance / Å','Symmetry 2'], [1.2,1.2,2.4,2.4], 9.5),
        'angles': (['原子1','原子2','原子3','角度 / °','对称码1','对称码3'] if zh else ['Atom 1','Atom 2','Atom 3','Angle / °','Sym. 1','Sym. 3'], [.9,.9,.9,1.5,1.5,1.5], 9.5),
        'hbonds': (['D–H···A','D–H / Å','H···A / Å','D···A / Å','角度 / °','对称码A'] if zh else ['D–H···A','D–H / Å','H···A / Å','D···A / Å','Angle / °','Sym. A'], [1.8,.9,.9,1.3,1,1.3], 9),
        'symmetry': (['编号','对称操作'] if zh else ['ID','Symmetry operation'], [1,6.2], 9.5),
    }

TITLES={
    'main':('晶体数据与结构精修','Crystal data and structure refinement'),
    'atoms':('原子分数坐标、位移参数与占有率','Fractional atomic coordinates, displacement parameters and occupancies'),
    'ani':('各向异性位移参数（Å²）','Anisotropic displacement parameters (Å²)'),
    'bonds':('键长','Bond lengths'),
    'angles':('键角','Bond angles'),
    'hbonds':('氢键几何','Hydrogen-bond geometry'),
    'symmetry':('对称操作','Symmetry operations'),
}

def report_value(tag,value,zh):
    if not value:return '未提供' if zh else 'Not supplied'
    if tag in ('_diffrn_radiation_type','_reflns_threshold_expression'):
        for code,glyph in [(r'\a','α'),(r'\b','β'),(r'\s','σ'),(r'\l','λ')]:
            value=value.replace(code,glyph)
        for target in ('Mo','Cu','Ag','Co','Fe','Cr'):
            if value.startswith(target+'K'):
                value=target+' '+value[len(target):]
                break
    if zh:
        terms={
            '_space_group_crystal_system':{'triclinic':'三斜','monoclinic':'单斜','orthorhombic':'正交','tetragonal':'四方','trigonal':'三方','hexagonal':'六方','cubic':'立方'},
            '_exptl_crystal_colour':{'green':'绿色','red':'红色','yellow':'黄色','blue':'蓝色','orange':'橙色','black':'黑色','white':'白色','brown':'棕色','colourless':'无色','colorless':'无色','clear light colorless':'无色透明','clear light yellow':'透明浅黄色'},
            '_exptl_crystal_description':{'block':'块状','plate':'片状','needle':'针状','prism':'棱柱状','rod':'棒状'}
        }
        value=terms.get(tag,{}).get(value.lower(),value)
    return value

def prepare_report_tables(cif):
    """Build the Chinese and English table XML while an authorized validation runs."""
    from copy import deepcopy
    from docx import Document
    from docx.table import Table
    start=time.perf_counter()
    data=extract(cif,for_tables=True)
    scratch=Document()
    prepared={'zh':{},'en':{}}
    zh_layouts=table_layouts(True)
    en_layouts=table_layouts(False)
    for key,(headers,widths,size) in zh_layouts.items():
        if not data[key]:continue
        table=_table(scratch,headers,data[key],widths,size)
        prepared['zh'][key]=table._tbl
        english=Table(deepcopy(table._tbl),scratch._body)
        for cell,header in zip(english.rows[0].cells,en_layouts[key][0],strict=True):
            cell.paragraphs[0].runs[0].text=header
        prepared['en'][key]=english._tbl
    return data,prepared,start,time.perf_counter()

def build_reports(cif,official,notes,output,qa,figure=None):
    data,tables,_,_=prepare_report_tables(cif)
    return build_from_dataset(cif,data,official,notes,output,qa,prepared=tables)

def build_from_dataset(cif,data,official,notes,output,qa,figure=None,prepared=None):
    """Save tables from one shared CIF. Optional audit JSON stays outside customer Word."""
    from copy import deepcopy
    from docx import Document
    from docx.shared import Cm,Pt,RGBColor
    from docx.oxml import OxmlElement
    from docx.oxml.ns import qn
    from docx.enum.text import WD_ALIGN_PARAGRAPH
    from report_typography import apply as apply_typography
    if data['cif_sha256']!=sha(cif):raise ValueError('Frozen CIF changed after report table extraction')
    if qa is not None:
        qa=Path(qa)
        write_json(qa/'table_dataset.json',data)
    scalars=normalized_scalars(data['scalars'])
    numeric_hash=hashlib.sha256(json.dumps(data,sort_keys=True).encode()).hexdigest()
    counts={k:len(data[k]) for k in table_layouts(True)}
    outputs={};typography={}
    for lang in ('zh','en'):
        zh=lang=='zh'
        doc=Document();sec=doc.sections[0]
        sec.page_width=Cm(21);sec.page_height=Cm(29.7)
        sec.top_margin=sec.bottom_margin=Cm(1.7);sec.left_margin=sec.right_margin=Cm(1.35)
        normal=doc.styles['Normal']
        normal.font.name='Times New Roman';normal.font.size=Pt(10)
        normal.element.get_or_add_rPr().rFonts.set(qn('w:eastAsia'),'宋体')
        normal.paragraph_format.space_after=Pt(1);normal.paragraph_format.space_before=Pt(1)
        normal.paragraph_format.line_spacing=1.0
        heading=doc.styles['Heading 2']
        heading.font.name='Times New Roman';heading.font.size=Pt(11);heading.font.color.rgb=RGBColor(0,0,0)
        heading.font.bold=True;heading.element.get_or_add_rPr().rFonts.set(qn('w:eastAsia'),'宋体')
        heading.paragraph_format.space_before=Pt(9);heading.paragraph_format.space_after=Pt(3)
        heading.paragraph_format.keep_with_next=True
        footer=sec.footer.paragraphs[0];footer.alignment=WD_ALIGN_PARAGRAPH.RIGHT
        footer.add_run('Cairystal  ·  ').font.size=Pt(8)
        field=OxmlElement('w:fldSimple');field.set(qn('w:instr'),'PAGE');footer._p.append(field)
        number=0
        def caption(key):
            nonlocal number
            number+=1
            label=(f'表 {number}　' if zh else f'Table {number}. ')+TITLES[key][0 if zh else 1]
            if key=='main' and (notes or {}).get('provisional'):
                label+=('（候选模型）' if zh else ' (provisional model)')
            doc.add_paragraph(label,'Heading 2')
        caption('main')
        values=[]
        for cn,en,tags in FIELDS:
            tags=tags if isinstance(tags,list) else [tags]
            if (notes or {}).get('provisional') and tags==['_chemical_formula_sum']:
                cn,en='当前模型计数式','Current model atom-count formula'
            value=' / '.join(report_value(tag.lower(),scalars.get(tag.lower()),zh) for tag in tags)
            values.append([cn if zh else en,value])
        _table(doc,('项目','数值') if zh else ('Item','Value'),values,[3.05,4.1])
        for key,(headers,widths,size) in table_layouts(zh).items():
            if not counts[key]:continue
            caption(key)
            if prepared is None:_table(doc,headers,data[key],widths,size)
            else:doc._element.body.insert_element_before(deepcopy(prepared[lang][key]),'w:sectPr')
        typography[lang]=apply_typography(doc)
        name='晶体学报表_中文.docx' if zh else 'Crystallographic_Report_EN.docx'
        path=Path(output)/name;doc.save(path)
        outputs[lang]={'path':str(path),'sha256':sha(path),'data_sha256':numeric_hash}
    record={'outputs':outputs,'table_source':'shared_frozen_cif_dataset','cif_sha256':data['cif_sha256'],
            'row_counts':counts,'visual_review':'not_requested','typography':typography,'format':'tables_only'}
    if qa is not None:write_json(qa/'report_build.json',record)
    return record


def word_render_error(result, log):
    if result['process_state']=='timeout':
        detail='timed out during Word PDF export'
    elif '80070005' in log.read_bytes().decode('utf-8',errors='replace').upper():
        detail='access denied by Windows (0x80070005)'
    else:
        detail=f"exit {result['returncode']}"
    return ValueError(f'Word render failed ({detail}); see {log}')


def render_reports(reports,qa,renderer,pdftoppm,soffice=None,powershell=None,render_cache=None):
    """Select the supplied renderer once; render both languages; retain only internal previews."""
    from pypdf import PdfReader
    started=time.perf_counter();timings={}
    from report_render_cache import contract,restore
    qa=Path(qa)
    stamp,context_reason=contract(reports,renderer,pdftoppm,soffice,powershell)
    reused,cache_reason=restore(render_cache,qa,reports,stamp)
    if reused is not None:
        reused['elapsed_s']=round(time.perf_counter()-started,6)
        write_json(qa/'render_manifest.json',reused)
        return reused
    timings['cache_preflight']=round(time.perf_counter()-started,6)
    render_dir=qa/'render';render_dir.mkdir();jobs=[]
    for lang,rec in reports['outputs'].items():
        folder=render_dir/lang;folder.mkdir()
        jobs.append({'language':lang,'docx':str(Path(rec['path']).absolute()),'pdf':str((folder/'report.pdf').absolute())})
    if renderer=='word':
        if os.name!='nt':raise ValueError('Word COM renderer requires Windows')
        if not powershell or not Path(powershell).is_file():raise ValueError('Supply the approved host PowerShell executable with --powershell; do not change execution policies')
        config=qa/'render_config.json';write_json(config,jobs)
        script=qa/'render_word.ps1'
        script.write_text('''param([string]$ConfigPath)
$ErrorActionPreference='Stop'
$jobs=Get-Content -LiteralPath $ConfigPath -Raw -Encoding UTF8 | ConvertFrom-Json
$word=New-Object -ComObject Word.Application
$word.Visible=$false
$word.DisplayAlerts=0
try { foreach($j in $jobs) { $doc=$null; try { $doc=$word.Documents.Open([string]$j.docx,$false,$true); $doc.ExportAsFixedFormat([string]$j.pdf,17) } finally { if($null -ne $doc){$doc.Close(0)} } } }
finally { $word.Quit(); [void][System.Runtime.InteropServices.Marshal]::ReleaseComObject($word) }
''',encoding='utf-8-sig')
        cmd=[powershell,'-NoProfile','-File',str(script),'-ConfigPath',str(config)]
        result=run_command(cmd,qa,qa/'renderer.log',240)
        timings['word_pdf_export']=result['elapsed_s']
        if result['returncode']!=0 or result['process_state']!='finished':raise word_render_error(result,qa/'renderer.log')
    elif renderer=='libreoffice':
        if not soffice:raise ValueError('Supply --soffice for LibreOffice renderer')
        for j in jobs:
            folder=Path(j['pdf']).parent;profile=folder/'lo_profile';profile.mkdir()
            res=run_command([soffice,'-env:UserInstallation='+profile.as_uri(),'--headless','--convert-to','pdf','--outdir',folder,j['docx']],qa,folder/'renderer.log',180)
            timings['libreoffice_pdf_export_'+j['language']]=res['elapsed_s']
            generated=folder/(Path(j['docx']).stem+'.pdf')
            if res['returncode'] or not generated.exists():raise ValueError('LibreOffice render failed')
            generated.rename(j['pdf'])
    else:raise ValueError('Choose an available renderer: word or libreoffice')
    for j in jobs:
        pdf=Path(j['pdf']);prefix=pdf.parent/'page';res=run_command([pdftoppm,'-r','110','-png',pdf,prefix],qa,pdf.parent/'raster.log',180)
        timings['page_raster_'+j['language']]=res['elapsed_s']
        pages=sorted(pdf.parent.glob('page-*.png'))
        if res['returncode'] or len(pages)!=len(PdfReader(pdf).pages):raise ValueError('Incomplete rendered page set')
        j['pages']=[{'path':str(p),'sha256':sha(p)} for p in pages];j['pdf_sha256']=sha(pdf)
    final_stamp,final_reason=contract(reports,renderer,pdftoppm,soffice,powershell)
    if final_stamp!=stamp:
        stamp=None;context_reason='Document/render context changed during rendering; cache disabled'
    record={'renderer':renderer,'jobs':jobs,'visual_review':'pending','timings_s':timings,
        'cache_hit':False,'cache_miss_reason':context_reason or cache_reason,
        'render_contract':stamp,'elapsed_s':round(time.perf_counter()-started,6)}
    write_json(qa/'render_manifest.json',record);return record


def main():
    import argparse
    import tempfile
    parser=argparse.ArgumentParser(description='Export Chinese and English Word tables from one final CIF.')
    parser.add_argument('--cif',required=True,type=Path)
    parser.add_argument('--output',required=True,type=Path,help='New directory for the two DOCX files')
    args=parser.parse_args()
    target=args.output.absolute()
    if target.exists():parser.error('Choose a new output directory: '+str(target))
    target.parent.mkdir(parents=True,exist_ok=True)
    with tempfile.TemporaryDirectory(dir=target.parent) as scratch:
        staged=Path(scratch)/'tables'
        staged.mkdir()
        build_reports(args.cif,None,{},staged,None)
        staged.rename(target)
    print(target)


if __name__=='__main__':main()
