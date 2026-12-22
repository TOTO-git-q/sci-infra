"""1104Z NI/TOST exception is narrow, source-bound and algorithmically honest."""
import copy
import pytest
import content_gate as gate
from test_assoc_content_integration import render

FIELDS = ['term','estimate','ci_low','ci_high','ci_level','alpha','margin',
          'margin_lower','framing','test','direction','p_noninferiority',
          'p_lower_bound','p_upper_bound','p_tost','verdict']

def make(tmp_path, framing='equivalence', overrides=None, name='fixture_ni.csv'):
    record = dict(zip(FIELDS, ['arm','.08','-.03','.19','.9','.05','.5','-.5',
        'equivalence','one-sided Wald z test','NA','NA','.02','.03','.03',
        'equivalence was demonstrated']))
    if framing == 'non-inferiority':
        record.update(framing=framing,margin_lower='NA',direction='higher-is-worse',
            p_noninferiority='.03',p_lower_bound='NA',p_upper_bound='NA',p_tost='NA',
            verdict='non-inferiority was demonstrated')
    record.update(overrides or {})
    return render(tmp_path,name,[FIELDS,[record[k] for k in FIELDS]])

@pytest.mark.parametrize('framing',['equivalence','non-inferiority'])
def test_declared_ninety_percent_decision_interval_passes(tmp_path,framing):
    row,ctx,text=make(tmp_path,framing)
    assert gate.evaluate_artifact(tmp_path,row,ctx)['checks']['FT-T05']['status']=='pass'
    assert '90% CI' in text and 'alpha = 0.05' in text and 'margin = 0.5' in text
    if framing == 'equivalence': assert 'two one-sided tests' in text and 'lower margin = -0.5' in text
    else: assert 'only one one-sided test is performed' in text and 'two one-sided tests' not in text

@pytest.mark.parametrize('overrides',[
    {'alpha':'.1','ci_level':'.8'}, {'alpha':'.1'}, {'margin':'NA'},
    {'framing':'superiority'}, {'test':'bootstrap'}, {'p_tost':'.01'},
    {'margin_lower':'.8'}, {'p_upper_bound':'NA'}, {'p_lower_bound':'-1'},
])
def test_other_intervals_or_incomplete_scientific_declarations_block(tmp_path,overrides):
    row,ctx,_=make(tmp_path,overrides=overrides)
    assert gate.evaluate_artifact(tmp_path,row,ctx)['checks']['FT-T05']['status']=='blocked'

@pytest.mark.parametrize('mutation',['missing_proof','wrong_family','partial_rows','wrong_test_name','missing_margin_note','false_header','ni_claims_tost'])
def test_forged_or_incomplete_display_evidence_cannot_enable_exception(tmp_path,mutation):
    row,ctx,text=make(tmp_path,'non-inferiority' if mutation=='ni_claims_tost' else 'equivalence')
    if mutation=='missing_proof':row.pop('decision_interval')
    if mutation=='wrong_family':ctx['module']='rcs-analysis'
    if mutation=='partial_rows':row['decision_interval']['rows']=[]
    if mutation=='wrong_test_name':row['decision_interval']['test_names']=['ordinary Wald']
    replacements={'missing_margin_note':('lower margin = -0.5','lower bound withheld'),
        'false_header':('90% CI','95% CI'),
        'ni_claims_tost':('only one one-sided test is performed','two one-sided tests are performed')}
    if mutation in replacements:
        p=tmp_path/row['path'];p.write_text(text.replace(*replacements[mutation]));row['sha256']=gate.digest(p)
    assert gate.evaluate_artifact(tmp_path,row,ctx)['checks']['FT-T05']['status']=='blocked'

def test_generic_ninety_percent_table_stays_blocked_and_ninetyfive_passes(tmp_path):
    a=tmp_path/'a';a.mkdir();row,ctx,_=make(a,name='ordinary.csv')
    assert gate.evaluate_artifact(a,row,ctx)['checks']['FT-T05']['status']=='blocked'
    b=tmp_path/'b';b.mkdir();row,ctx,_=make(b,name='ordinary.csv',overrides={'ci_level':'.95'})
    assert gate.evaluate_artifact(b,row,ctx)['checks']['FT-T05']['status']=='pass'
