"""Display-only adapters from existing aggregate machine tables.

No input dataset, model object, fitting library, or RNG is read here. Unknown
columns/labels are left blocked instead of guessed into publication readiness.
"""
from pathlib import Path
import csv
import json
import re
import content_gate as gate
import module_output
import content_columns

FIRST_SIX = {"baseline-table","assoc-workflow","rcs-analysis","cpm-pipeline","descriptive-distribution","diagnostic-accuracy"}

WORDS = {
 'fdr':'False-discovery-rate adjustment','model1':'Model 1','model2':'Model 2','model3':'Model 3',
 'rcs_point_contrast':'Spline point contrast','primary_cutpoint':'Prespecified cut-off',
 'roc':'Receiver operating characteristic','apparent':'Apparent performance',
 'boot_corrected':'Bootstrap-corrected performance','c_index':'Concordance index',
 'calibration_intercept':'Calibration intercept','calibration_slope':'Calibration slope',
 'brier_score':'Brier score','mean':'Mean','quantile':'Quantile','quantile_difference':'Quantile difference',
 'mean_difference':'Mean difference','proportion':'Proportion','proportion_difference':'Proportion difference','smd':'Standardized difference','cdf':'Cumulative proportion',
 'weighted_quantile':'Weighted quantile','standardized_mean':'Standardized mean',
 'all':'All participants','none':'None','reference':'Reference','comparison':'Comparison',
 'contrast':'Comparison','lrt_glm':'Likelihood-ratio test','lrt':'Likelihood-ratio test','f_glm':'F test','wald_f_design_df':'Design-based Wald F test',
 'coxph':'Cox proportional hazards model test','svycoxph':'Design-based Cox model Wald test','svyglm':'Design-based Wald test',
 'glm':'Wald test','lm':'Wald test','stats::glm':'Wald test','stats::lm':'Wald test',
 'binom.test':'Exact binomial test',"pROC::ci.auc(method='delong')":'DeLong confidence interval',
 'wilcox.test':'Wilcoxon rank-sum test','t.test':'Student t test','chisq.test':'Pearson chi-squared test',
 'fisher.test':'Fisher exact test', 'wald':'Wald test', 'logistic':'Logistic regression',
 'rcs_overall':'Overall spline test','rcs_nonlinearity':'Spline nonlinearity test','rcs_threshold':'Threshold analysis',
 'single_line':'Single linear slope','below_cut':'Below threshold','above_cut':'Above threshold','slope_change':'Slope change',
 'inflection_point':'Inflection point','threshold_lrt':'Likelihood-ratio test','threshold_davies':'Davies test',
 'calibration_slope':'Calibration slope','calibration_intercept':'Calibration intercept','logistic_intercept':'Intercept',
 'boot_optimism':'Bootstrap optimism','external_validation':'External validation','split_validation':'Split-sample validation',
 'split_sample_sensitivity':'Split-sample sensitivity analysis','risk_score':'Prediction model',
 'test_set':'Held-out sample','train_set':'Training sample','dca_model':'Prediction model',
 'net_benefit':'Net benefit','nagelkerke_r2':'Explained variation','optimism_corrected':'Optimism-corrected',
 'primary':'Primary analysis','sensitivity':'Sensitivity analysis','complete_case':'Complete-case analysis',
 'calibration_in_the_large':'Calibration intercept','brier':'Brier score',
}
WORDS.update({
 'n':'N','n_total':'Total N','n_complete':'Complete-case N','ir':'Incidence rate','A_class_defining':'Class-defining indicators','B_external':'External characteristics','n_events':'event count','n_pairs':'pairwise-comparison count','not_reported':'Not reported',
 'mean_diff':'Mean difference','risk_diff':'Risk difference','risk_difference':'Risk difference',
 'absolute_risk':'Absolute risk','observed_agreement':'Observed agreement',
 'kappa_none':'Unweighted kappa','hce_door_door':'Outcome-ranking probability analysis',
 'a_x_m':'Exposure-mediator interaction','c_prime':'Direct path','pabak_prevalence_adjusted_bias_adjusted_kappa_':'Prevalence-adjusted bias-adjusted kappa',
 'trend_linear':'Linear trend','trend_omnibus':'Overall trend test','trend_poly_quadratic':'Quadratic trend',
 'joinpoint':'Joinpoint model','joinpoint_aapc':'Average annual percentage change',
 'AAPC_clegg':'Average annual percentage change (Clegg method)',
 'AAPC_muggeo':'Average annual percentage change (Muggeo method)',
 'td_cs_death':'Time-dependent cause-specific death model','td_cs_discharge':'Time-dependent cause-specific discharge model',
 'naive_cs_death':'Baseline-classified cause-specific death model','naive_cs_discharge':'Baseline-classified cause-specific discharge model',
})
WORDS.update({
 'bias_index':'Bias index','prevalence_index':'Prevalence index','placebo_outcome':'Placebo outcome',
 'placebo_time':'Placebo intervention time','drm_linear_2stage':'Two-stage linear dose-response model',
 'linear_trend_per_unit':'Linear trend per unit dose','ic_sp':'Semiparametric interval-censored model',
 'weibull_aft':'Weibull accelerated failure-time model','weibull_ph':'Weibull proportional-hazards model',
 'its_main':'Primary interrupted time-series model','level_change':'Level change','pre_trend':'Pre-intervention trend',
 'level_estimate':'Level-change estimate','slope_estimate':'Slope-change estimate',
 '.lc_time_c':'Time','.lc_time_c.trend':'Time slope','lc_time_c':'Time','lmer_primary':'Primary mixed-effects model',
 'n_unweighted':'unweighted N','R2_exposure':'Exposure variance explained','R2_outcome':'Outcome variance explained',
 'ivw_fit':'Inverse-variance weighted estimator','mr_egger_fit':'MR-Egger estimator',
 'weighted_median_fit':'Weighted-median estimator','weighted_mode_fit':'Weighted-mode estimator',
 'prediction_model':'Prediction model','primary_random_reml':'Random-effects model with restricted maximum likelihood',
 'nma_random_vs_reference':'Random-effects network comparisons against the reference',
 'chisq_or_fisher':'Pearson chi-squared or Fisher exact test',
 'common_support_low':'Common-support lower bound','common_support_high':'Common-support upper bound',
 'coverage_pct':'Common-support coverage percentage','ps_max_control':'Comparison-group maximum score',
 'ps_min_control':'Comparison-group minimum score','ps_max_treated':'Treated-group maximum score',
 'ps_min_treated':'Treated-group minimum score','n_control_outside_common_support':'Comparison participants outside common support',
 'n_treated_outside_common_support':'Treated participants outside common support'})
ABBREVIATIONS={'CI':'confidence interval','OR':'odds ratio','HR':'hazard ratio','RR':'risk ratio',
 'SD':'standard deviation','SE':'standard error','IQR':'interquartile range','AUC':'area under the curve',
 'ROC':'receiver operating characteristic','DCA':'decision curve analysis','BMI':'body mass index',
 'ICU':'intensive care unit','Q1':'first quartile','Q3':'third quartile',
 'SMD':'standardized mean difference','BH':'Benjamini-Hochberg','CONSORT':'Consolidated Standards of Reporting Trials'}

def label(value, meta):
    if value in gate.MISSING: return '--'
    if value in meta: return meta[value]['label']
    if value in WORDS: return WORDS[value]
    for key in sorted(meta,key=len,reverse=True):
        if value.startswith(key) and len(value)>len(key) and not value[len(key)].isalpha():
            value=meta[key]['label']+' '+value[len(key):];break
    # Replace only declared technical terms; never fabricate names from snake case.
    if value.startswith('specific_agreement_'):
        suffix=value.removeprefix('specific_agreement_')
        matches=[m['label']for m in meta.values()if re.sub(r'[^a-z0-9]+','_',m['label'].lower()).strip('_')==suffix]
        if len(matches)==1:return 'Specific agreement: '+matches[0]
    for key in sorted(WORDS,key=len,reverse=True):
        value=re.sub(r'(?<![A-Za-z0-9_])'+re.escape(key)+r'(?![A-Za-z0-9_])',lambda m:WORDS[key],value)
    match=re.fullmatch(r'n_ps_(above|below|outside)_([0-9._]+)',value)
    if match:return 'Scores '+match[1]+' '+match[2].replace('_',' to ')
    for pattern,template in [(r'joinpoint_segment_(\d+)', 'Joinpoint segment {}'),
                             (r'change_at_([0-9.]+)', 'Change at time {}'),
                             (r'quantile_([0-9.]+)', 'Quantile {}'),
                             (r'cause_specific_event(\d+)', 'Cause-specific model for event {}'),
                             (r'finegray_event(\d+)', 'Fine-Gray model for event {}'),
                             (r'adjusted_absrisk_event(\d+)', 'Adjusted absolute risk for event {}')]:
        match=re.fullmatch(pattern,value)
        if match:return template.format(match[1])
    return value


def pointer(path, i, column): return {'path':path,'row':i,'column':column}
def cell(path,i,column,fmt='text',**kw): return {'format':fmt,'sources':[pointer(path,i,column)],**kw}
def write_json(path,value):
    path.parent.mkdir(exist_ok=True,parents=True)
    path.write_text(json.dumps(value,ensure_ascii=False,indent=2,allow_nan=False)+'\n',encoding='utf-8')

# Reader columns are deliberate, stable projections. Machine audit/provenance
# columns remain intact in the source and indexed as such; no fitted value is changed.
SPECIAL={
 'exposure_levels':('Exposure level definitions',[('level','Level','source_label'),('definition','Definition','text'),('n_unweighted','N','count'),('events','Events','count'),('weighted_pct','Weighted percentage','number'),('role','Role','source_label'),('trend_score','Trend score','number')]),
 'quantile_detail':('Exposure quantile definitions',[('quartile','Quantile','text'),('cutpoint_low','Lower cut-point','number'),('cutpoint_high','Upper cut-point','number'),('n_unweighted','N','count'),('weighted_pct','Weighted percentage','number'),('trend_score','Trend score','number')]),
 'trend_test':('Trend tests',[('analysis_id','Model','source_label'),('trend_estimate','Trend estimate','number'),('trend_p','P value','p'),('design_df','Degrees of freedom','number')]),
 'dca_summary':('Decision-curve estimates',[('label','Strategy','source_label'),('n','N','count'),('threshold','Threshold probability','number'),('net_benefit','Net benefit','number')]),
 'sample_size':('Sample-size assessment',[('criterion','Criterion','text'),('sample_size','Required N','count'),('shrinkage','Shrinkage','number'),('parameters','Parameters','count'),('cox_snell_r2_assumed','Assumed explained variation','number'),('events_per_parameter','Events per parameter','number')]),
 'pv_by_prevalence':('Predictive values at specified prevalence',[('prevalence','Prevalence','percent'),('ppv','Positive predictive value','percent'),('npv','Negative predictive value','percent')]),
 'participant_flow':('Participant counts',[('Stage','Stage','text'),('N','N','count')]),
 'contingency_2x2':('Diagnostic classification counts',[(' ','Classification','text'),('Positive','Reference positive','count'),('Negative','Reference negative','count'),('Total','Total','count')]),
}


def render_table(root, module, source, target, context):
    source_path=source.relative_to(root).as_posix()
    with source.open(newline='',encoding='utf-8-sig') as f:
        reader=csv.DictReader(f);data=list(reader);columns=reader.fieldnames or []
    meta=context['var_meta']; variables=context.get('required_variables',[])
    cells=[]; headers=[]; title='Analysis estimates'; omitted=[]
    table1_layout=(context.get('table_layouts') or {}).get(source.name) if module=='baseline-table' else None
    canonical={'estimate','ci_low','ci_high'} <= set(columns)
    p1 = module not in FIRST_SIX
    audit_omitted=[]
    if p1:
        title=context.get('table_description') or 'Analysis results'
        selected,audit_omitted=content_columns.plan(columns,data,meta,module)
    elif canonical:
        title={'assoc-workflow':'Association estimates','cpm-pipeline':'Prediction-model estimates',
               'diagnostic-accuracy':'Diagnostic-accuracy estimates','rcs-analysis':'Spline contrasts'}.get(module,title)
        selected=[(c,h,'source_label') for c,h in [('analysis_id','Analysis'),('scenario','Procedure'),('term','Characteristic'),('level','Level')] if c in columns]
        if module=='assoc-workflow' and source.stem.endswith('subgroup_detail') and 'stratum_var' in columns:
            selected=[('stratum_var','Characteristic','source_label'),('term','Level','source_label')]
        if 'level' not in columns and 'term' in columns and context.get('model_levels'):
            selected.append(('__factor_level','Level','factor_level'))
        selected += [('estimate','Effect (95% CI)','effect_ci')]
        selected += [(c,h,fmt) for c,h,fmt in [('p_value','P value','p'),('n_unweighted','N','count'),('n_events','Events','count')] if c in columns]
        if module=='assoc-workflow' and source.stem.endswith('_ni'):
            title='Non-inferiority or equivalence estimates'
            selected += [(c,h,f) for c,h,f in [
                ('model','Model','source_label'),('framing','Framing','text'),
                ('margin','Margin','number'),('margin_lower','Lower margin','number'),
                ('direction','Harm direction','text'),('p_noninferiority','Non-inferiority P','p'),
                ('p_tost','TOST P','p'),('verdict','Decision','text'),
                ('margin_rationale','Margin rationale','text')] if c in columns]

    elif source.name.endswith('table1_data.csv'):
        title='Participant characteristics'
        audit={'variable','level','row_type','var_type','summary_stat','n_groups','test_name','test_r_call','p_value','p_adjusted','p_adj_method','smd','smd_type','missing_n','missing_pct','missing_pct_weighted','weighted','notes','reader_label','reader_p_value','reader_p_adjusted','reader_p_trend','p_trend','trend_test'}
        selected=[('variable','Characteristic','source_label'),('level','Level','source_label')]
        # Group columns are written as grp_<strata level label>; the reader header is the level label itself.
        selected += [(c,label(c,meta).capitalize() if c=='overall' else (c[4:] if c.startswith('grp_') and c[4:].strip() else label(c,meta)),'aggregate_summary') for c in columns if c not in audit]
        selected += [('p_value','P value','p'),('smd','Standardized difference','number')]
        if table1_layout:
            if not isinstance(table1_layout,dict) or any(c not in columns or not isinstance(h,str) or not h.strip() for c,h in table1_layout.items()):
                raise ValueError('invalid Table 1 reader layout')
            formats={'reader_label':'text','p_value':'table1_p','p_adjusted':'table1_p','p_trend':'table1_p','smd':'table1_smd'}
            selected=[(c,h,formats.get(c,'aggregate_summary')) for c,h in table1_layout.items()]

    elif module=='descriptive-distribution' and source.name.endswith('estimates.csv'):
        title='Distribution summaries'
        selected=[('group','Group','source_label'),('statistic','Statistic','source_label'),('grid','Grid','number'),
          ('estimate','Estimate (95% CI)','effect_ci'),('n','N','count')]
    else:
        selected=None
        for key,(title0,cols) in SPECIAL.items():
            if source.stem.endswith(key): title=title0; selected=list(cols);break
        if selected is None:
            # An unknown source is never converted by guessing the meaning of a number.
            return None

    if module=='assoc-workflow' and source.stem.endswith('quantile_detail'):
        original_headers=context.get('reader_headers',{}).get(source.name,{})
        # Preserve this route's source-bound rate/cluster columns and explanatory
        # binary note; do not collapse all quantile products to a six-column view.
        for c,h,f in [('events','Events','count'),('exposure_time','Exposure time','number'),
            ('incidence_density','Incidence density','number'),('rate_unit','Rate multiplier','number'),
            ('offset_unit_label','Denominator unit','text'),('n_clusters_represented','Clusters represented','count'),
            ('non_events','Non-events','count'),('note','Note','text')]:
            if c in columns:
                header=original_headers.get(c,h)
                selected.append((c,header if isinstance(header,str) and header.strip() else h,f))
    selected=[(c,h,f) for c,h,f in selected if c in columns or c=='__factor_level']
    if data and not table1_layout:
        kept=[]
        for c,h,fmt in selected:
            if c!='__factor_level' and all(r.get(c,'') in gate.MISSING for r in data): omitted.append(h)
            else: kept.append((c,h,fmt))
        selected=kept
    confidence_levels=sorted({float(r['ci_level']) for r in data if r.get('ci_level') not in gate.MISSING}) if 'ci_level' in columns else [float(context.get('confidence_level',.95))]
    if len(confidence_levels)==1:
        selected=[(c,h.replace('95% CI',f'{confidence_levels[0]*100:g}% CI'),f) for c,h,f in selected]
    headers=[h for c,h,f in selected]
    for i,r in enumerate(data,1):
        row=[]
        for c,h,fmt in selected:
            if isinstance(fmt,dict):
                item={'format':fmt['format'],'sources':[pointer(source_path,i,k) for k in fmt['columns']]}
            elif fmt=='effect_ci':
                low='ci_low' if 'ci_low' in columns else 'ci_lower'; high='ci_high' if 'ci_high' in columns else 'ci_upper'
                item={'format':fmt,'sources':[pointer(source_path,i,k) for k in [c,low,high]]}
            else: item=cell(source_path,i,'term' if fmt=='factor_level' else c,fmt)
            if module=='assoc-workflow' and (c=='level' or c=='term' and r.get('stratum') not in (None, *gate.MISSING)):
                variable = next((r.get(k) for k in ('stratum_var','group','term') if r.get(k) not in (None, *gate.MISSING)), context.get('exposure_variable'))
                mapping = (context.get('level_labels') or {}).get(variable, {})
                if mapping: item.update(format='source_level', level_labels=mapping)
            if fmt=='source_label' and c in ('term','variable','stratum_var'):
                item.update(with_units=True,contrast=canonical)
            if isinstance(fmt,str) and fmt in ('p','p_preformatted'): item["style"]=context.get("journal", "generic")
            if p1 and c=='value' and (r.get('statistic') in content_columns.COUNTS or r.get('statistic') in ('n_complete',)):item['format']='count'
            if fmt=='table1_p':
                item['sources'].append(pointer(source_path,i,'reader_'+c))
                item['style']=context.get('journal','generic')
            if fmt=='table1_smd':item['sources'].append(pointer(source_path,i,'row_type'))
            if fmt=='aggregate_summary':
                item.update(variable=r['variable'],summary_stat='n_count' if r.get('row_type')=='missing' else r['summary_stat'])
            if module=='descriptive-distribution' and c=='estimate':
                # Outcome-scale summaries convert back to original units. CDF/proportions remain fractions.
                variable=context.get('outcome_variable')
                if variable in meta and meta[variable]['scale']!=1 and r['statistic'] not in ('cdf','proportion','proportion_difference','smd'):
                    item.update(format='summary_ci',multiplier=meta[variable]['scale'],variable=variable,scale_role='to_original')
            if module=='assoc-workflow' and fmt=='effect_ci' and 'level' in columns:
                variable=r.get('term')
                levels=(context.get('model_levels') or {}).get(variable, [])
                if levels and r.get('level') == levels[0] and r.get('stratum_var') in (None, *gate.MISSING):
                    level_path='qc/model_levels.json'
                    write_json(root/level_path,context['model_levels'])
                    item.update(format='model_effect',variable=variable,model_levels_path=level_path)
                    item['sources'].append(pointer(source_path,i,'level'))
                    if 'effect_type' in columns:item['sources'].append(pointer(source_path,i,'effect_type'))
            variable=None
            if module=='assoc-workflow' and source.stem.endswith('quantile_detail') and c in ('cutpoint_low','cutpoint_high','trend_score'):
                variable=context.get('exposure_variable')
            elif module=='rcs-analysis' and r.get('level')=='inflection_point' and c=='estimate':
                variable=context.get('exposure_variable');item['format']='summary_ci'
            elif module=='descriptive-distribution' and c=='grid' and r.get('statistic')=='cdf':
                variable=context.get('outcome_variable')
            if variable in meta:
                item.update(multiplier=meta[variable]['scale'],variable=variable,scale_role='to_original')
            row.append(item)
        cells.append(row)
    if not data:
        headers=['Result']; cells=[[{'format':'literal','value':'No results reported'}]]
    hashes={source_path:gate.digest(source)}
    if (root/'qc/model_levels.json').is_file(): hashes['qc/model_levels.json']=gate.digest(root/'qc/model_levels.json')
    formatted=[[gate.format_cell(c,root,hashes,meta) for c in r] for r in cells]
    if table1_layout and formatted:
        empty=[j for j in range(len(selected)) if all(r[j] in gate.MISSING for r in formatted)]
        omitted.extend(headers[j] for j in empty)
        selected=[v for j,v in enumerate(selected) if j not in empty]
        headers=[v for j,v in enumerate(headers) if j not in empty]
        cells=[[v for j,v in enumerate(row) if j not in empty] for row in cells]
        formatted=[[v for j,v in enumerate(row) if j not in empty] for row in formatted]
    methods=sorted(set(label(r.get('test_name',''),meta) for r in data if r.get('test_name','') not in gate.MISSING))
    if not methods and p1: methods=[context.get('model_description') or 'Declared analysis method unavailable']
    if not methods: methods=['Benjamini-Hochberg adjustment'] if data and all(r.get('scenario')=='fdr' for r in data) else (['Descriptive summary'] if not canonical else ['Model-based confidence interval'])
    units=[];scale_roles={}
    for v in variables:
        if v in meta and meta[v]['unit']:
            m=meta[v];contrast=(f"per {m['scale']:g} " if m['scale']!=1 and canonical else '')+m['unit']
            units.append(f"{m['label']} ({contrast})")
            if m['scale']!=1:
                if not p1:scale_roles[v]='per_original_units' if canonical else 'to_original'
                elif canonical and v==context.get('exposure_variable'):scale_roles[v]='per_original_units'
    foot=['; '.join(methods)+'.']
    if any('NR' in value for row in formatted for value in row): foot.append('NR: Not reported under the original module reporting decision.')
    if units: foot.append('Units: '+ '; '.join(units)+'.')
    adjustments=[v for v in context.get('adjustment_variables',[]) if v]
    if adjustments: foot.append('Adjustment variables: '+', '.join(meta.get(v,{}).get('label',v) for v in adjustments)+'.')
    decision_interval=None
    if module=='assoc-workflow' and source.stem.endswith('_ni'):
        try:
            notes=[gate.decision_interval_footnote(record) for record in data]
            if not notes: raise ValueError('empty decision table')
            foot.extend(dict.fromkeys(notes))
            decision_interval={'source':source_path,'rows':list(range(1,len(data)+1)),
                'test_names':['TOST' if record['framing']=='equivalence' else 'NI margin' for record in data]}
        except (KeyError,TypeError,ValueError):
            foot.append('Original decision-interval metadata is incomplete; the non-95% submission gate remains closed. No interval is recalculated.')
    if omitted:foot.append('Empty columns omitted: '+', '.join(omitted)+'.')
    if audit_omitted:foot.append('Model identity hashes remain in the machine audit record.')
    # Reference rows are model identities, not newly estimated coefficients.
    # Their labels bind to the captured fitted levels, and no group N is guessed.
    categories=[]
    if p1:
        categories=append_model_references(root,selected,cells,formatted,data,hashes,context,foot)
    for variable,levels in (context.get('model_levels') or {}).items():
        if p1:continue
        relevant=[i for i,r in enumerate(data) if (r.get('term')==variable or r.get('term','').startswith(variable+'=')) and r.get('stratum_var') in (None, *gate.MISSING) and r.get('row_role')!='subgroup_header']
        if not canonical or not relevant or 'Level' not in headers: continue
        indices=[i for i in relevant if ('level' not in columns or data[i].get('level') in levels) and data[i].get('contrast') not in ('per_unit','trend') and
                 (data[i].get('level') not in gate.MISSING if 'level' in columns else '=' in data[i].get('term',''))]
        shown=[data[i].get('level') if 'level' in columns else data[i]['term'].split('=',1)[1] for i in indices]
        level_path='qc/model_levels.json';write_json(root/level_path,context['model_levels']);hashes[level_path]=gate.digest(root/level_path)
        if levels[0] not in shown and 'level' not in columns:
            reference_path='qc/model_level_labels.csv'
            source_rows=[(v,lv) for v,lvs in context['model_levels'].items() for lv in lvs]
            with (root/reference_path).open('w',newline='') as f:csv.writer(f).writerows([['variable','level']]+source_rows)
            hashes[reference_path]=gate.digest(root/reference_path)
            n=source_rows.index((variable,levels[0]))+1
            ref=[]
            for c,h,fmt in selected:
                if h=='Characteristic': item={'format':'label','variable':variable}
                elif h=='Level': item=cell(reference_path,n,'level','source_label')
                elif fmt=='effect_ci':item={'format':'literal','value':'Reference'}
                else:item={'format':'literal','value':'--'}
                ref.append(item)
            indices.append(len(formatted));shown.append(levels[0]);cells.append(ref)
            formatted.append([gate.format_cell(c,root,hashes,meta) for c in ref])
        categories.append({'variable':variable,'model_levels_path':level_path,'display_levels':shown,
            'reference':levels[0],'display_rows':indices,'display_column':headers.index('Level'), 'level_labels':(context.get('level_labels') or {}).get(variable,{})})
        if levels[0] in shown:foot.append('Reference: '+(context.get('level_labels') or {}).get(variable,{}).get(levels[0],label(levels[0],meta))+'.')
    if module=='assoc-workflow' and source.stem.endswith('exposure_levels'):
        variable=context.get('exposure_variable')
        levels=(context.get('model_levels') or {}).get(variable, [])
        if levels:
            level_path='qc/model_levels.json'
            write_json(root/level_path,context['model_levels']);hashes[level_path]=gate.digest(root/level_path)
            mapping=(context.get('level_labels') or {}).get(variable,{})
            categories.append({'variable':variable,'model_levels_path':level_path,
                'display_levels':[r['level'] for r in data], 'reference':levels[0],
                'display_rows':list(range(len(data))), 'display_column':headers.index('Level'),
                'level_labels':mapping})
            foot.append('Reference: '+mapping.get(levels[0],label(levels[0],meta))+'.')
    # Module-authored definitional footnote for this table (e.g. which side of a cut point is closed).
    note=(context.get('table_notes') or {}).get(source.name)
    if isinstance(note,str) and note.strip():
        # Keep the renderer's full statistical explanation and other notes.
        statement=re.search(r'Between-group comparisons used[^\n]*',note)
        if statement and all(m in statement.group() for m in methods):
            foot.remove('; '.join(methods)+'.')
        if note not in foot:foot.insert(0,note.strip())
    all_text=' '.join([title]+headers+[x for r in formatted for x in r]+foot)
    definitions={k:v for k,v in ABBREVIATIONS.items() if re.search(r'\b'+k+r'\b',all_text)}
    if definitions:foot.append('; '.join(k+': '+v for k,v in definitions.items())+'.')
    def escape(s):return s.replace('|','\\|').replace('\n',' ')
    # Markdown indentation is presentational; the gate compares trimmed cells.
    rendered=[list(r) for r in formatted]
    if table1_layout and headers and headers[0]=='Characteristic':
        for r,record in zip(rendered,data):
            if record.get('row_type') in ('level','missing'):r[0]='  '+r[0]

    target.parent.mkdir(parents=True,exist_ok=True)
    target.write_text('**'+title+'**\n\n| '+' | '.join(map(escape,headers))+' |\n| '+' | '.join(['---']*len(headers))+' |\n'+'\n'.join('| '+' | '.join(map(escape,r))+' |' for r in rendered)+'\n\n'+'\n'.join(foot)+'\n',encoding='utf-8')
    display=target.with_suffix('.display.csv')
    with display.open('w',newline='',encoding='utf-8') as f:csv.writer(f).writerows([headers]+formatted)
    return {'path':target.relative_to(root).as_posix(),'kind':'table','sha256':gate.digest(target),
      'variables':variables,'scale_roles':scale_roles,'categories':categories,
      'unresolved_units':(['Person-time original unit'] if module=='dose-response-meta' and any(r.get('type')=='ir'for r in data) and not meta.get('person_time',{}).get('unit') else []),
      'confidence_levels':confidence_levels,'decision_interval':decision_interval,
      'unmapped_headers':[h for c,h,f in selected if p1 and c==h and c not in meta and c not in content_columns.HEADERS and c not in content_columns.COUNTS and c not in content_columns.P_VALUES and (not c or not any(ch.isupper() for ch in c))],
      'model_level_inventory_pending':bool(p1 and (canonical or any(isinstance(f,dict) for c,h,f in selected)) and any(c in columns for c in ('term','var','variable')) and not context.get('model_levels_verified') and module in {'ordinal-regression','quantile-regression','longitudinal-change','competing-risks','causal-mediation','interaction-analysis','propensity-score','interval-censored-survival','survival-nonph','self-controlled','did-analysis','its-analysis','target-trial'}),
      'cells':cells,'source_hashes':hashes,
      'display_csv':display.relative_to(root).as_posix(),'abbreviations':definitions,'test_methods':methods,
      'adjustment_variables':adjustments,'omitted_columns':omitted,'summary':f'This table shows {title.lower()}.'}


def append_model_references(root,selected,cells,formatted,data,hashes,context,foot):
    import copy
    meta=context['var_meta'];levels_map=context.get('model_levels') or {}
    cols=[c for c,h,f in selected]
    variable_col=next((c for c in ('var','variable','term') if c in cols),None)
    if not variable_col or 'level' not in cols or not levels_map:return []
    # A test or outcome-distribution table has no coefficient contrast to complete.
    effect_cols=[i for i,(c,h,f) in enumerate(selected) if f=='effect_ci' or isinstance(f,dict) and f.get('format')=='effect_ci']
    if not effect_cols:return []
    level_path='qc/model_levels.json';write_json(root/level_path,levels_map);hashes[level_path]=gate.digest(root/level_path)
    source_rows=[(v,lv)for v,lvs in levels_map.items()for lv in lvs]
    reference_path='qc/model_level_labels.csv'
    with(root/reference_path).open('w',newline='')as f:csv.writer(f).writerows([['variable','level']]+source_rows)
    hashes[reference_path]=gate.digest(root/reference_path)
    categories=[];groups=[c for c in ('tier','analysis_id','model','stat','tau')if c in cols]
    for variable,levels in levels_map.items():
        matching=[i for i,r in enumerate(data)if r.get(variable_col)==variable]
        buckets={}
        for i in matching:
            key=tuple(data[i].get(c,'')for c in groups);buckets.setdefault(key,[]).append(i)
        for key,indices0 in buckets.items():
            indices=list(indices0);shown=[data[i].get('level','')for i in indices]
            if not any(lv in levels for lv in shown):continue
            if levels[0] not in shown:
                n=source_rows.index((variable,levels[0]))+1;ref=[]
                for j,(c,h,fmt)in enumerate(selected):
                    if c==variable_col:item={'format':'label','variable':variable}
                    elif c=='level':item=cell(reference_path,n,'level','source_label')
                    elif c in groups:item=copy.deepcopy(cells[indices0[0]][j])
                    elif j in effect_cols or c=='label':item={'format':'literal','value':'Reference'}
                    else:item={'format':'literal','value':'--'}
                    ref.append(item)
                indices.append(len(formatted));shown.append(levels[0]);cells.append(ref)
                formatted.append([gate.format_cell(c,root,hashes,meta)for c in ref])
            categories.append({'variable':variable,'model_levels_path':level_path,'display_levels':shown,
                'reference':levels[0],'display_rows':indices,'display_column':cols.index('level')})
            note='Reference: '+label(levels[0],meta)+'.'
            if note not in foot:foot.append(note)
    return categories


def render_knol(root,target,context):
    """Existing Knol cross-table with every displayed numeric cell source-bound."""
    k=context['knol'];prefix=context['prefix'];meta=context['var_meta']
    names={name:f'tables/{prefix}_{name}.csv'for name in ('knol_cells','knol_strata','interaction_measures')}
    tables={name:list(csv.DictReader((root/path).open()))for name,path in names.items()}
    hashes={path:gate.digest(root/path)for path in names.values()}
    a=k['exposure_a'];b=k['exposure_b'];measure=k['measure']
    levels={a:k['a_levels'],b:k['b_levels']}
    lp='qc/knol_model_levels.json';write_json(root/lp,levels);hashes[lp]=gate.digest(root/lp)
    ref='qc/knol_level_labels.csv';source_rows=[(v,lv)for v,lvs in levels.items()for lv in lvs]
    with(root/ref).open('w',newline='')as f:csv.writer(f).writerows([['variable','level']]+source_rows)
    hashes[ref]=gate.digest(root/ref)
    def joined(template,parts):return {'format':'template','template':template,'parts':parts}
    def c(name,i,col,fmt='text'):return cell(names[name],i,col,fmt)
    def cell_estimate(av,bv):
        i=next(i for i,r in enumerate(tables['knol_cells'],1)if float(r['a_level'])==av and float(r['b_level'])==bv)
        estimate={'format':'reference_effect','sources':[pointer(names['knol_cells'],i,v)for v in ('estimate','ci_low','ci_high','is_reference')]}
        if tables['knol_cells'][i-1]['is_reference'] in ('TRUE','True'):
            return joined('{0}/{1}  {2}',[c('knol_cells',i,'n_with_outcome','count'),c('knol_cells',i,'n_without_outcome','count'),estimate])
        return joined('{0}/{1}  {2}; {3}',[c('knol_cells',i,'n_with_outcome','count'),c('knol_cells',i,'n_without_outcome','count'),estimate,c('knol_cells',i,'p_value','p_labeled')])
    def strata(i):
        est={'format':'effect_ci','sources':[pointer(names['knol_strata'],i,v)for v in ('estimate','ci_low','ci_high')]}
        return joined('{0}; {1}',[est,c('knol_strata',i,'p_value','p_labeled')])
    headers=['Stratum',meta[a]['label']+' = '+label(levels[a][0],meta),meta[a]['label']+' = '+label(levels[a][1],meta),measure+' (95% CI) within each stratum']
    cells=[]
    for bv in (0,1):
        idx=source_rows.index((b,levels[b][bv]))+1
        level=joined('{0} = {1}',[{'format':'label','variable':b},cell(ref,idx,'level','source_label')])
        cells.append([level,cell_estimate(0,bv),cell_estimate(1,bv),strata(bv+1)])
    if k['mode']=='interaction':cells.append([{'format':'literal','value':'Contrasts within first-exposure strata'},strata(3),strata(4),{'format':'literal','value':'--'}])
    formatted=[[gate.format_cell(x,root,hashes,meta)for x in row]for row in cells]
    bindings=[]
    for term in ('RERI','AP','SI','multiplicative'):
        i=next((i for i,r in enumerate(tables['interaction_measures'],1)if r['term']==term),None)
        if i is None:continue
        estimate={'format':'effect_ci','sources':[pointer(names['interaction_measures'],i,v)for v in ('estimate','ci_low','ci_high')]}
        heading={'RERI':'Relative excess risk due to interaction','AP':'Attributable proportion due to interaction','SI':'Synergy index','multiplicative':'Multiplicative interaction'}[term]
        if tables['interaction_measures'][i-1].get('p_value') not in gate.MISSING:
            bindings.append(joined(heading+': {0}; {1}.',[estimate,c('interaction_measures',i,'p_value','p_labeled')]))
        else:bindings.append(joined(heading+': {0}.',[estimate]))
    methods=sorted(set(label(r.get('test_name',''),meta)for r in tables['interaction_measures']if r.get('test_name') not in gate.MISSING))
    if not methods:methods=['Declared interaction-test method unavailable']
    reference=joined('Reference: {0} = {1}; {2} = {3}.',[{'format':'label','variable':a},cell(ref,source_rows.index((a,levels[a][0]))+1,'level','source_label'),{'format':'label','variable':b},cell(ref,source_rows.index((b,levels[b][0]))+1,'level','source_label')])
    bindings.append(reference)
    foot=[gate.format_cell(x,root,hashes,meta)for x in bindings]+['; '.join(methods)+'.',
          'Counts with and without the outcome are unweighted; model-adjusted estimates cannot be recomputed directly from these counts.',
          'CI: confidence interval; '+measure+': '+ABBREVIATIONS[measure]+'.']
    adj=context.get('adjustment_variables',[])
    if adj:foot.append('Adjustment variables: '+', '.join(meta.get(v,{}).get('label',v)for v in adj)+'.')
    variables=context.get('required_variables',[])
    for v in variables:
        if v in meta and meta[v]['unit']:foot.append(meta[v]['label']+' ('+meta[v]['unit']+').')
    title='Effect modification between '+meta[a]['label']+' and '+meta[b]['label']
    esc=lambda s:s.replace('|','\\|').replace('\n',' ')
    target.write_text('**'+title+'**\n\n| '+' | '.join(map(esc,headers))+' |\n| '+' | '.join(['---']*4)+' |\n'+'\n'.join('| '+' | '.join(map(esc,r))+' |'for r in formatted)+'\n\n'+'\n'.join(foot)+'\n')
    display=target.with_suffix('.display.csv')
    with display.open('w',newline='')as f:csv.writer(f).writerows([headers]+formatted)
    categories=[{'variable':a,'model_levels_path':lp,'display_levels':levels[a],'reference':levels[a][0],'display_headers':[1,2],'label_prefix':meta[a]['label']+' = '},
       {'variable':b,'model_levels_path':lp,'display_levels':levels[b],'reference':levels[b][0],'display_rows':[0,1],'display_column':0,'label_prefix':meta[b]['label']+' = '}]
    return {'path':target.relative_to(root).as_posix(),'kind':'table','sha256':gate.digest(target),'variables':variables,
      'source_hashes':hashes,'cells':cells,'categories':categories,'display_csv':display.relative_to(root).as_posix(),
      'scale_roles':{},'abbreviations':{'CI':'confidence interval',measure:ABBREVIATIONS[measure]},
      'test_methods':methods,'adjustment_variables':adj,'footnote_bindings':bindings,'summary':'This table shows stratum-specific associations and interaction contrasts.'}


def produce(root,capture):
    root=Path(root);module=capture['module']
    raw_meta=capture.get('var_meta') or {}
    capture['var_meta']=gate.normalize_var_meta(raw_meta)
    files=list(root.rglob('*')); artifacts=[];errors=[]
    for f in files:
        if not f.is_file() or f.suffix!='.md':continue
        rel=f.relative_to(root).as_posix();meta=module_output.declared_metadata(rel,module) or {}
        if meta.get('kind')!='table':continue
        source=f.with_suffix('.csv')
        if module=='baseline-table' and f.stem.endswith('_table1'):source=f.with_name(f.stem+'_data.csv')
        if module=='interaction-analysis' and f.stem.endswith('_knol_table') and capture.get('knol'):
            row=render_knol(root,f,capture)
            if row:artifacts.append(row)
            continue
        if not source.exists():continue
        try:
            row=render_table(root,module,source,f,capture)
        except (ValueError,KeyError,TypeError,IndexError) as exc:
            errors.append({'path':rel,'error':str(exc)})
            row=None
        if row:artifacts.append(row)
    if module in ('rcs-analysis','descriptive-distribution'):
        pattern='*effect_table.csv' if module=='rcs-analysis' else '*estimates.csv'
        for f in root.rglob(pattern):
            row=render_table(root,module,f,root/'tables'/f'{f.stem}_display.md',capture)
            if row:artifacts.append(row)
    counts=[]
    for source in root.glob('tables/*case_flow.csv'):
        with source.open() as stream:
            for row in csv.DictReader(stream):
                if row.get('stage')=='analysed':
                    try:
                        n=gate.numeric(row.get('n_remaining'))
                        if n is not None and n.is_integer(): counts.append(int(n))
                    except ValueError: pass
    counts=sorted(set(counts))
    n_caption=('N = '+', '.join(f'{n:,}' for n in counts)+' '+capture.get('count_unit','analysis units')+' in the corresponding analyses.') if counts else ''
    # Bind existing machine identity columns for figure row/legend labels,
    # including engines whose tables have their own reader renderer. No values
    # are copied or recomputed, and display CSVs cannot certify themselves.
    figure_label_hashes = {f.relative_to(root).as_posix(): gate.digest(f)
                          for f in root.glob('tables/*.csv') if not f.name.endswith('.display.csv')}
    # Each PDF and PNG is individually gated and binds the same interval capture.
    for plot in capture.get('plots',[]):
        stem=plot['stem'];pdf=stem+'.pdf';png=stem+'.png';hashes=dict(figure_label_hashes)
        role_path=capture.get('figure_role_inputs_path')
        if role_path:hashes[role_path]=gate.digest(gate.confined(root,role_path))
        for rel in (pdf,png):
            if (root/rel).is_file():hashes[rel]=gate.digest(root/rel)
        bounds=[];intervals=[];interval_path=plot.get('interval_path')
        if interval_path and (root/interval_path).is_file():
            hashes[interval_path]=gate.digest(root/interval_path)
            with (root/interval_path).open() as f: values=list(csv.DictReader(f))
            for i,r in enumerate(values,1):
                bounds.append((float(r['low']),float(r['high'])))
                intervals.append({'low':pointer(interval_path,i,'low'),'high':pointer(interval_path,i,'high')})
        caption={'what':plot.get('what','Aggregate '+Path(stem).name.removeprefix(capture.get('prefix','')+'_').replace('_',' ')+' estimates.'),'model':plot.get('model',capture.get('model_description','Model description unavailable.')),
          'reference':plot.get('reference','Reference is defined by the analysis model.'),'n':plot.get('n',n_caption)}
        if module=='dta-meta' and Path(stem).name.endswith('_forest'):
            caption['what'] += ' Counts show events/total at the left of each estimate.'
        if module=='meta-engine' and Path(stem).name=='forest_loo':
            caption['reference'] += ' The solid line denotes the null; the dashed line denotes the overall effect.'
        details=plot.get('caption_details') or []
        if details:caption['details']=' '.join(str(x) for x in details)
        caption_path='draft/'+Path(stem).name+'_caption.md';(root/'draft').mkdir(exist_ok=True)
        (root/caption_path).write_text(' '.join(caption.values())+'\n')
        for rel in (pdf,png):
            if not (root/rel).exists():continue
            metadata=module_output.declared_metadata(rel,module) or {}
            metadata=module_output.resolve_figure_metadata(rel,metadata,[(p.relative_to(root).as_posix(),str(p)) for p in root.glob('qc/*_figure_metadata.json')])
            # Prefer explicit M04 run metadata when present.
            row={'path':rel,'kind':'figure','sha256':gate.digest(root/rel),'pdf':pdf,'png':png,
                'variables':plot.get('variables',[]) if plot.get('axis_variables_verified') else plot.get('variables') or capture['required_variables'],
                'axis_variables_verified':plot.get('axis_variables_verified',False),'source_hashes':hashes,
                'scaled_variable_display_pending':module not in FIRST_SIX and any(capture['var_meta'].get(v,{}).get('scale',1)!=1 for v in (plot.get('variables') or capture['required_variables'])),
                'plot_title':plot.get('plot_title'),'plot_caption':plot.get('plot_caption'),
                'figure_type':metadata.get('figure_type'),'estimate_drawn':plot.get('estimate_drawn'),
                'estimate_line_drawn':plot.get('estimate_line_drawn'),'panels':plot.get('panels'),
                'interval_geoms':plot.get('interval_geoms',[]),'interval_source':intervals,'panel_intervals_covered':plot.get('panel_intervals_covered'),
                'caption':caption,'caption_path':caption_path,'figure_role_inputs_path':role_path}
            if bounds:row['interval_extent']={'count':len(bounds),'low':min(x for x,y in bounds),'high':max(y for x,y in bounds)}
            artifacts.append(row)
    context={k:capture.get(k) for k in ('module','labels_supplied','var_meta','required_variables','level_labels','table_notes')}
    context.update(schema_version=gate.EVIDENCE_VERSION,artifacts=artifacts)
    if errors:write_json(root/'qc'/(capture.get('prefix','run')+'_content_adapter_errors.json'),errors)
    write_json(root/'qc'/(capture.get('prefix','run')+'_content_evidence.json'),context)
    return context
