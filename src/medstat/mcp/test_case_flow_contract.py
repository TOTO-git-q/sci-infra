"""Synthetic denominator regression; no patient or private aggregate fixtures."""
import csv
import json
import os
import pytest
from pathlib import Path
import publication
import module_output


def write(root, path, rows):
    p=root/path;p.parent.mkdir(parents=True,exist_ok=True)
    fields=list(dict.fromkeys(k for r in rows for k in r))
    with p.open('w',newline='') as f:
        w=csv.DictWriter(f,fields);w.writeheader();w.writerows(rows)


def test_empty_prefix_and_multiple_same_id_denominators(tmp_path):
    write(tmp_path,'tables/case_flow.csv',[{'analysis_id':'m','stage':'analysed','n_remaining':8},
                                          {'analysis_id':'m','stage':'analysed','n_remaining':7}])
    write(tmp_path,'tables/effect.csv',[{'analysis_id':'m','term':'a','n_unweighted':8},
                                       {'analysis_id':'m','term':'b','n_unweighted':7}])
    assert publication._case_flow_check(str(tmp_path),['tables/effect.csv'])=={'status':'checked','mismatches':[]}


def test_exact_id_wins_over_wildcard(tmp_path):
    write(tmp_path,'tables/x_case_flow.csv',[{'analysis_id':'*','stage':'analysed','n_remaining':8},
                                            {'analysis_id':'m','stage':'analysed','n_remaining':7}])
    write(tmp_path,'tables/effect.csv',[{'analysis_id':'m','term':'a','n_unweighted':8}])
    assert len(publication._case_flow_check(str(tmp_path),['tables/effect.csv'])['mismatches'])==1


def test_larger_than_input_is_not_hidden_by_matching_effect(tmp_path):
    write(tmp_path,'tables/x_case_flow.csv',[{'analysis_id':'m','stage':'input','n_remaining':2},
                                            {'analysis_id':'m','stage':'analysed','n_remaining':10}])
    write(tmp_path,'tables/effect.csv',[{'analysis_id':'m','term':'a','n_unweighted':10}])
    assert publication._case_flow_check(str(tmp_path),['tables/effect.csv'])['mismatches'][0]['reason']=='invalid_input_analysed_path'


def test_missing_n_not_zero_and_unweighted_preferred(tmp_path):
    write(tmp_path,'tables/x_case_flow.csv',[{'analysis_id':'m','stage':'analysed','n_remaining':2}])
    write(tmp_path,'tables/effect.csv',[{'analysis_id':'m','term':'a','n_unweighted':2,'n_total':10},
                                       {'analysis_id':'m','term':'b','n_unweighted':'NA'}])
    assert publication._case_flow_check(str(tmp_path),['tables/effect.csv'])['mismatches']==[]


def test_flow_only_analysis_checks_input_terminal_path(tmp_path):
    # Design audits, Table 1, sample-size and class models have no canonical
    # effect table. Still enforce the independently recorded flow boundary.
    write(tmp_path,'tables/x_case_flow.csv',[{'analysis_id':'design','stage':'input','n_remaining':5},
                                            {'analysis_id':'design','stage':'analysed','n_remaining':4}])
    assert publication._case_flow_check(str(tmp_path),[])=={'status':'checked','mismatches':[]}
    write(tmp_path,'tables/x_case_flow.csv',[{'analysis_id':'design','stage':'input','n_remaining':5},
                                            {'analysis_id':'design','stage':'analysed','n_remaining':6}])
    result=publication._case_flow_check(str(tmp_path),[])
    assert result['status']=='checked'
    assert result['mismatches'][0]['reason']=='invalid_input_analysed_path'


def test_release_only_flow_does_not_claim_hidden_input_was_checked(tmp_path):
    write(tmp_path,'tables/x_case_flow.csv',[{'analysis_id':'group_1','stage':'analysed','n_remaining':12}])
    assert publication._case_flow_check(str(tmp_path),[])=={'status':'not_checked','mismatches':[]}


@pytest.mark.skipif(not os.environ.get('MEDSTAT_FLOW_EDGE_SMOKES'), reason='external synthetic flow-edge runs required')
def test_subflow_boundaries_and_frozen_numerical_csvs():
    cases=json.loads(Path(os.environ['MEDSTAT_FLOW_EDGE_SMOKES']).read_text())
    assert len(cases)>=3
    for case in cases:
        out=Path(case['outdir']);before=Path(case['before_dir'])
        canonical=[];compared=0
        for rel,path in publication.safe_walk_under(str(out))[0]:
            meta=module_output.declared_metadata(rel,case['module'])
            if meta and meta['role']=='effect_table':canonical.append(rel)
            old=before/rel
            if rel.endswith('.csv') and old.is_file() and not any(k in rel for k in ('case_flow','conditions','provenance')):
                assert old.read_bytes()==Path(path).read_bytes(),rel
                compared+=1
        assert compared>=1
        check=publication._case_flow_check(str(out),canonical)
        assert check['status']=='checked'
        assert check['mismatches']==[],check['mismatches']


@pytest.mark.parametrize('field,value', [('n','20.5'),('n_remaining','17.5'),('n_events','1.5'),('n_events','-1'),('n_remaining','Infinity')])
def test_case_flow_requires_nonnegative_integral_counts(tmp_path,field,value):
    rows=[{'analysis_id':'m','stage':'input','n':20,'n_remaining':20,'n_events':''},
          {'analysis_id':'m','stage':'analysed','n':17,'n_remaining':17,'n_events':2}]
    rows[-1][field]=value
    write(tmp_path,'tables/x_case_flow.csv',rows)
    result=publication._case_flow_check(str(tmp_path),[])
    assert any(x.get('reason')=='invalid_case_flow_integer_count' for x in result['mismatches'])


def test_decimal_denominators_do_not_pass_by_agreeing(tmp_path):
    write(tmp_path,'tables/x_case_flow.csv',[{'analysis_id':'m','stage':'input','n_remaining':'20.5'},
                                            {'analysis_id':'m','stage':'analysed','n_remaining':'17.5'}])
    write(tmp_path,'tables/effect.csv',[{'analysis_id':'m','term':'a','n_unweighted':'17.5'}])
    assert publication._case_flow_check(str(tmp_path),['tables/effect.csv'])['mismatches']


def test_integer_numeric_serializations_remain_valid(tmp_path):
    write(tmp_path,'tables/x_case_flow.csv',[{'analysis_id':'m','stage':'input','n_remaining':'2e1'},
                                            {'analysis_id':'m','stage':'analysed','n_remaining':'17.0'}])
    write(tmp_path,'tables/effect.csv',[{'analysis_id':'m','term':'a','n_unweighted':'17'}])
    assert not publication._case_flow_check(str(tmp_path),['tables/effect.csv'])['mismatches']
