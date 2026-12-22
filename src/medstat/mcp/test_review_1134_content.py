"""Keep module withholding decisions and validate actual rendered image data."""
import copy,csv,json,struct,zlib
from pathlib import Path
import pytest
import content_gate as gate
from test_content_p1 import table,context
from test_content_gate import figure

@pytest.mark.parametrize('marker',[{'reported':'FALSE'},{'withheld':'TRUE'},{'estimable':'FALSE'},{'status':'not_reported'},{'status':'withheld'},{'status':'not_estimable'},{'status':'suppression'}])
def test_source_reporting_decision_suppresses_retained_numeric_audit_values(tmp_path,marker):
    ctx=context('causal-mediation');ctx['model_levels']={}
    row,ctx=table(tmp_path,[['analysis','proportion_mediated','ci_low','ci_high',*marker],['Indirect effect','.87654','.76543','.98765',*marker.values()]],ctx)
    for p in [tmp_path/row['path'],tmp_path/row['display_csv']]:
        text=p.read_text();assert 'NR' in text
        assert all(x not in text for x in ('0.88','0.77','0.99','87.65','76.54','98.77'))
    result=gate.evaluate_artifact(tmp_path,row,ctx)
    assert result['checks']['FT-T07']['status']=='pass'
    assert '.87654'in (tmp_path/'tables/estimates.csv').read_text() # canonical audit unchanged


def test_declared_reported_values_remain_exactly_source_bound(tmp_path):
    ctx=context('causal-mediation');ctx['model_levels']={}
    row,ctx=table(tmp_path,[['proportion_mediated','ci_low','ci_high','reported'],['.87654','.76543','.98765','TRUE']],ctx)
    assert '0.88 (0.77, 0.99)'in (tmp_path/row['path']).read_text()
    assert gate.evaluate_artifact(tmp_path,row,ctx)['checks']['FT-T07']['status']=='pass'


def test_forged_text_formatter_does_not_bypass_original_withholding(tmp_path):
    ctx=context('causal-mediation');ctx['model_levels']={}
    row,ctx=table(tmp_path,[['estimate','ci_low','ci_high','reported'],['.87654','.76543','.98765','FALSE']],ctx)
    item=row['cells'][0][0];item['format']='text';item['sources']=item['sources'][:1]
    assert gate.format_cell(item,tmp_path,row['source_hashes'],ctx['var_meta'])=='NR'
    p=tmp_path/row['path'];p.write_text(p.read_text().replace('| NR |','| 0.87654 |',1));row['sha256']=gate.digest(p)
    assert gate.evaluate_artifact(tmp_path,row,ctx)['checks']['FT-T07']['status']=='blocked'


@pytest.mark.parametrize('value',['NR','NE','withheld','not estimable'])
def test_original_nonreporting_literal_is_not_interpreted_as_a_number(tmp_path,value):
    ctx=context();ctx['model_levels']={}
    row,ctx=table(tmp_path,[['estimate','ci_low','ci_high'],[value,'NA','NA']],ctx)
    assert 'NR'in (tmp_path/row['path']).read_text()
    assert gate.evaluate_artifact(tmp_path,row,ctx)['checks']['FT-T07']['status']=='pass'


@pytest.mark.parametrize('damage',['signature_only','truncated','bad_crc','zero_width','no_idat','bad_zlib'])
def test_png_requires_complete_decodable_image(figure,damage):
    root,row,ctx=figure;p=root/'figure.png';raw=p.read_bytes()
    if damage=='signature_only':raw=raw[:8]
    elif damage=='truncated':raw=raw[:-20]
    elif damage=='bad_crc':raw=raw[:29]+bytes([raw[29]^1])+raw[30:]
    elif damage=='zero_width':
        header=bytes(4)+raw[20:29];raw=raw[:16]+header+struct.pack('>I',zlib.crc32(b'IHDR'+header)&0xffffffff)+raw[33:]
    elif damage=='bad_zlib':
        data=b'invalid compressed pixel stream';raw=raw[:33]+struct.pack('>I',len(data))+b'IDAT'+data+struct.pack('>I',zlib.crc32(b'IDAT'+data)&0xffffffff)+raw[-12:]
    else:raw=raw[:33]+struct.pack('>I',0)+b'IEND'+struct.pack('>I',zlib.crc32(b'IEND')&0xffffffff)
    p.write_bytes(raw);row['sha256']=gate.digest(p);row['source_hashes']['figure.png']=gate.digest(p)
    assert gate.evaluate_artifact(root,row,ctx)['checks']['FT-F07']['status']=='blocked'


def test_full_png_decode_positive(figure):
    root,row,ctx=figure;decoded=gate.png_preview(root/'figure.png')
    assert decoded=={'width':432,'height':288,'decoded':True}
    assert gate.evaluate_artifact(root,row,ctx)['checks']['FT-F07']['status']=='pass'


def change_pdf(root,row,lines):
    import fitz
    path=root/row['pdf'];doc=fitz.open(path)
    for point,text,size in lines:doc[0].insert_text(point,text,fontsize=size)
    dest=root/'actual.pdf';doc.save(dest);doc.close()
    row['pdf']='actual.pdf';row['source_hashes']['actual.pdf']=gate.digest(dest)
    row['plot_title']='';row['plot_caption']=''


@pytest.mark.parametrize('lines',[
    [((95,22),'Association of treatment with outcome',13)],
    [((90,22),'Completely undeclared study title',10)],
    [((70,286),'Unexpected explanatory caption text',7)],
    [((80,150),'Figure 7',10)],
    [((70,15),'Study',8),((70,25),'overview',8)],
    [((70,25),'Note: these estimates have a hidden caption.',8)],
    [((70,155),'Association between exposure and outcome.',8)],
])
def test_rendered_title_or_caption_blocks_even_with_empty_declarations(figure,lines):
    root,row,ctx=figure;change_pdf(root,row,lines)
    result=gate.evaluate_artifact(root,row,ctx)
    assert result['checks']['FT-F01']['status']=='blocked'


@pytest.mark.parametrize('panel',['A','B','Panel A'])
def test_short_actual_panel_labels_and_axis_text_are_permitted(figure,panel):
    root,row,ctx=figure;change_pdf(root,row,[((55,22),panel,11)])
    assert gate.evaluate_artifact(root,row,ctx)['checks']['FT-F01']['status']=='pass'


def test_producer_cannot_whitelist_unknown_margin_prose(figure):
    root,row,ctx=figure;change_pdf(root,row,[((60,22),'An unreviewed long title must not pass',11)])
    row['allowed_titles']=['An unreviewed long title must not pass']
    row['rendered_text_verified']=True
    assert gate.evaluate_artifact(root,row,ctx)['checks']['FT-F01']['status']=='blocked'


def test_withheld_prediction_interval_cannot_reappear_from_audit_bounds(tmp_path):
    ctx=context('meta-engine');ctx['model_levels']={}
    row,ctx=table(tmp_path,[['estimate','ci_low','ci_high','pi_lo','pi_hi','pi_reported'],['.87654','.76543','.98765','-.12345','1.23456','FALSE']],ctx)
    raw=(tmp_path/row['path']).read_text()
    assert '0.88 (0.77, 0.99)'in raw # reported confidence interval unchanged
    assert 'NR'in raw and '-0.12'not in raw and '1.23'not in raw
    assert gate.evaluate_artifact(tmp_path,row,ctx)['checks']['FT-T07']['status']=='pass'


def test_not_estimable_interval_does_not_hide_reported_point_estimate(tmp_path):
    ctx=context();ctx['model_levels']={}
    row,ctx=table(tmp_path,[['estimate','ci_low','ci_high','ci_status'],['.87654','.76543','.98765','not_estimable']],ctx)
    assert '0.88 (NR)'in (tmp_path/row['path']).read_text()
    assert gate.evaluate_artifact(tmp_path,row,ctx)['checks']['FT-T07']['status']=='pass'



@pytest.mark.parametrize('axis',['Component effect (log scale)','Win ratio (log scale)','Win odds (log scale)'])
def test_reviewed_effect_axes_are_not_mistaken_for_caption(figure,axis):
    root,row,ctx=figure
    import fitz
    path=root/'effect-axis.pdf';doc=fitz.open();p=doc.new_page(width=432,height=288)
    p.draw_line((50,240),(390,240));p.draw_line((50,40),(50,240))
    p.insert_text((120,270),axis,fontsize=10);doc.save(path);doc.close()
    assert gate.pdf_title_caption_audit(path,{}, {})['ok']
