"""Finite reader-column vocabulary for the P1 aggregate-output adapters.

No raw dataset or model is read. Unknown headers/values stay visible and blocked
by the shared FT scanner; technical names are not blindly title-cased.
"""
from __future__ import annotations

HEADERS = {'':'Characteristic','caliper':'Matching caliper',
 'analysis_id':'Analysis','analysis':'Analysis','estimator':'Estimator','role':'Role',
 'term':'Characteristic','var':'Variable','variable':'Variable','label':'Label','level':'Level',
 'tier':'Model','model':'Model','stat':'Statistic','statistic':'Statistic','tau':'Quantile probability',
 'measure':'Measure','coefficient':'Coefficient','method':'Method','engine':'Engine','engine_label':'Engine',
 'engine_short':'Engine','group':'Group','groups':'Groups','category':'Category','class':'Class',
 'component':'Component','endpoint':'Endpoint','comparison':'Comparison','contrast':'Contrast',
 'exposure':'Exposure term','outcome':'Outcome','outcome_type':'Outcome type','effect_type':'Effect measure',
 'exposure_value':'Exposure value','event_time':'Time relative to treatment','time':'Time',
 'event':'Event','predictor':'Predictor','covariate':'Covariate','mediator':'Mediator','path':'Path',
 'path_label':'Path','effect_name':'Effect','parameter':'Parameter','metric':'Metric','item':'Item',
 'study':'Study','study_id':'Study','author':'Author','year':'Year','treatment':'Treatment',
 'reference':'Reference','reference_group':'Reference group','comparison_group':'Comparison group',
 'primary':'Primary analysis','family':'Model family','dist':'Distribution','link':'Link',
 'estimate':'Estimate','ratio':'Ratio','probability':'Probability','surv':'Survival probability',
 'value':'Value','mean':'Mean','sd':'Standard deviation','se':'Standard error','est':'Coefficient',
 'statistic':'Test statistic','df':'Degrees of freedom','df1':'Numerator degrees of freedom',
 'design_df':'Design degrees of freedom','residual_df':'Residual degrees of freedom',
 'ci_method':'Interval method','ci_level':'Confidence level','se_type':'Variance method',
 'se_scale':'Standard-error scale','test':'Test','test_name':'Test','adjustment':'Adjustment',
 'p_adj_method':'Multiplicity adjustment','converged':'Converged','flagged':'Flagged',
 'continuity_corrected':'Continuity correction','binned':'Binned','retained':'Retained',
 'reversed':'Reverse scored','proportion':'Proportion','proportion_variance':'Proportion of variance',
 'cumulative_proportion':'Cumulative proportion','eigenvalue':'Eigenvalue','factors':'Factors',
 'communality':'Communality','uniqueness':'Uniqueness','rmsea':'Root mean square error of approximation',
 'rmsea_low':'Lower approximation-error limit','rmsea_high':'Upper approximation-error limit',
 'tli':'Tucker-Lewis index','cfi':'Comparative fit index','srmr':'Standardized root mean square residual',
 'aic':'Akaike information criterion','bic':'Bayesian information criterion',
 'loglik':'Log likelihood','npar':'Parameters','delta_aic':'Akaike criterion difference',
 'chisq':'Chi-squared statistic','rho':'Correlation','sensitivity':'Sensitivity','specificity':'Specificity',
 'tp':'True positives','fp':'False positives','fn':'False negatives','tn':'True negatives',
 'r_drop':'Item-rest correlation','r_total':'Item-total correlation',
 'alpha_if_deleted_raw':'Unstandardized alpha if item removed','alpha_if_deleted_std':'Standardized alpha if item removed',
 'below_030':'Below prespecified item-correlation criterion',
 'parallel_95th_percentile':'Parallel-analysis reference percentile','parallel_mean':'Parallel-analysis mean',
 'pi_low':'Lower prediction limit','pi_high':'Upper prediction limit',
 'power':'Power','alpha':'Significance level','sided':'Sidedness','dropout':'Anticipated dropout',
 'n1_recruit':'Group one recruitment N','n2_recruit':'Group two recruitment N',
 'n_total_recruit':'Total recruitment N','design':'Design','source':'Source',
 'note':'Note','notes':'Notes','severity':'Severity','status':'Status','action':'Action',
 'code':'Finding','message':'Explanation','imputation_method':'Imputation method',
 'missing_variable':'Missing variable','used_as_predictor':'Used as predictor','fmi':'Fraction of missing information',
 'pattern_rank':'Missingness-pattern rank','pct_missing':'Missing percentage',
 'pct_change':'Percentage change','relative_change_pct':'Relative percentage change',
 'proportion_mediated':'Proportion mediated','weighted':'Weighted','stratum':'Stratum',
 'stratum_var':'Stratification variable','stratum_label':'Stratum label',
 'person_years':'Person-years','rate':'Rate','horizon':'Time horizon','lag':'Lag',
 'start':'Start','end':'End','washout':'Washout','followup_weeks':'Follow-up weeks',
 'placebo_time':'Placebo intervention time','placebo_label':'Placebo intervention',
 'harmonics':'Harmonics','seasonality':'Seasonality','impact_model':'Impact model',
 'dispersion':'Dispersion','counterfactual':'Counterfactual prediction','fitted':'Fitted value',
 'log_hr_shift':'Log hazard-ratio shift','log_odds':'Log odds','logrr':'Log risk ratio',
 'conclusion_changed':'Conclusion changed','direction_changed':'Direction changed',
 'direction_consistent':'Direction consistent','significance_consistent':'Significance consistent',
 'sig_changed':'Significance changed','reported':'Reported','extrapolated':'Extrapolated',
}
COUNTS={
 'n':'N','n_unweighted':'N','n_events':'Events','events':'Events','n_obs':'Observations',
 'n_units':'Units','n_treated_units':'Treated units','n_clusters':'Clusters','n_periods':'Periods',
 'n_studies':'Studies','n_studies_reference':'Reference-group studies','n_studies_comparison':'Comparison-group studies',
 'n_participants':'Participants','n_records':'Records','n_total':'Total N','n_analytic':'Analysed N',
 'n_cc':'Complete-case N','n_mi':'Imputed-analysis N','n_missing':'Missing N','missing_n':'Missing N',
 'n_missing_in_pattern':'Missing variables in pattern','n_dose_groups':'Dose groups','n_timepoints':'Time points',
 'n_pre':'Pre-intervention observations','n_post':'Post-intervention observations',
 'n_perm':'Permutations','wild_bootstrap_reps':'Bootstrap replicates',
 'n1':'Group one N','n2':'Group two N','n.risk':'At risk','n.event':'Events','n.censor':'Censored',
 'cum.event':'Cumulative events','cum.censor':'Cumulative censoring','cases_total':'Total cases',
 'tp':'True positives','fp':'False positives','fn':'False negatives','tn':'True negatives',
}
TEXT_COLUMNS={'analysis_id','analysis','term','var','variable','label','level','tier','model','stat','statistic','category','class','component','endpoint','comparison','contrast','outcome','event','exposure_value','study','study_id','group','strata','stratum','treatment','reference','reference_group','comparison_group','engine','engine_label','engine_short','method','test','test_name','notes','note','parameter','metric','item'}
P_VALUES={'p_value','p_adjusted','p','P','P value','p-value','pval','p_asymptotic',
 'p_wild_bootstrap','p_joint_both_equations','p_joint','QM_p','diff_p','contrast_p',
 'level_p','slope_p','absolute_p','mi_p_value','cc_p_value','model1_p_value','model2_p_value','model3_p_value'}
TRIPLES=[('median','median_lo','median_hi','Median (95% CI)'),('rate_per_1000','rate_lo','rate_hi','Rate per thousand (95% CI)'),('.lc_time_c.trend','lower.CL','upper.CL','Time slope (95% CI)'),('counterfactual','cf_ci_low','cf_ci_high','Counterfactual estimate (95% CI)'),('network_TE','network_lower','network_upper','Network estimate (95% CI)'),('direct_TE','direct_lower','direct_upper','Direct estimate (95% CI)'),('indirect_TE','indirect_lower','indirect_upper','Indirect estimate (95% CI)'),('estimate','conf.low','conf.high','Estimate (95% CI)'),('proportion_mediated','ci_low','ci_high','Proportion mediated (95% CI)'),('naive_hr','naive_lo','naive_hi','Baseline-classified hazard ratio (95% CI)'),('td_hr','td_lo','td_hi','Time-dependent hazard ratio (95% CI)'),('estimate','ci_low','ci_high','Estimate (95% CI)'),('ratio','ci_low','ci_high','Ratio (95% CI)'),
 ('probability','ci_low','ci_high','Probability (95% CI)'),('surv','ci_low','ci_high','Survival probability (95% CI)'),
 ('model1_ratio','model1_ci_low','model1_ci_high','Model 1 (95% CI)'),
 ('model2_ratio','model2_ci_low','model2_ci_high','Model 2 (95% CI)'),
 ('model3_ratio','model3_ci_low','model3_ci_high','Model 3 (95% CI)'),
 ('estimate_reference','ci_low_reference','ci_high_reference','Reference estimate (95% CI)'),
 ('estimate_comparison','ci_low_comparison','ci_high_comparison','Comparison estimate (95% CI)'),
 ('difference','diff_ci_low','diff_ci_high','Difference (95% CI)'),
 ('odds_ratio','or_ci_low','or_ci_high','Odds ratio (95% CI)'),
 ('sensitivity','sens_ci_low','sens_ci_high','Sensitivity (95% CI)'),
 ('specificity','spec_ci_low','spec_ci_high','Specificity (95% CI)'),
 ('ic_ratio','ic_low','ic_high','Interval-censored model (95% CI)'),
 ('mid_ratio','mid_low','mid_high','Midpoint comparison (95% CI)'),
 ('mi_estimate','mi_ci_low','mi_ci_high','Imputed analysis (95% CI)'),
 ('cc_estimate','cc_ci_low','cc_ci_high','Complete-case analysis (95% CI)'),
 ('level_estimate','level_ci_low','level_ci_high','Level change (95% CI)'),
 ('slope_estimate','slope_ci_low','slope_ci_high','Slope change (95% CI)'),
 ('absolute_difference','absolute_ci_low','absolute_ci_high','Absolute difference (95% CI)'),
 ('contrast_estimate','contrast_ci_low','contrast_ci_high','Contrast (95% CI)'),
 ('rr','rr_ci_low','rr_ci_high','Risk ratio (95% CI)'),
 ('rate','rate_low','rate_high','Rate (95% CI)'),
]
HEADERS.update({
 'strata':'Stratum','std.error':'Standard error','conf.low':'Lower confidence limit','conf.high':'Upper confidence limit',
 'ci_low':'Lower confidence limit','ci_high':'Upper confidence limit','time_max':'Maximum follow-up time',
 'bias_index':'Bias index','prevalence_index':'Prevalence index','observed_agreement':'Observed agreement',
 'bias_direction':'Bias direction','hr_ratio':'Ratio of hazard ratios',
 'common_support_low':'Common-support lower bound','common_support_high':'Common-support upper bound',
 'coverage_pct':'Common-support coverage percentage','max_abs_smd':'Maximum absolute standardized difference',
 'ps_min_control':'Comparison-group minimum score','ps_max_control':'Comparison-group maximum score',
 'ps_min_treated':'Treated-group minimum score','ps_max_treated':'Treated-group maximum score',
 'naive_p':'Baseline-classified P value','td_p':'Time-dependent P value',
 'pm_ci_low':'Lower proportion-mediated limit','pm_ci_high':'Upper proportion-mediated limit'})
COUNTS.update({'n_pairs':'Pairwise comparisons','n_matched':'Matched N','n_treated_matched':'Matched treated N',
 'n_control_outside_common_support':'Comparison participants outside common support',
 'n_treated_outside_common_support':'Treated participants outside common support'})
P_VALUES.update(('naive_p','td_p'))
HEADERS.update({
 'AIC':'Akaike information criterion','BIC':'Bayesian information criterion','aBIC':'Sample-size-adjusted Bayesian information criterion',
 'CAIC':'Consistent Akaike information criterion','entropy':'Entropy','min_class_pct':'Minimum class percentage',
 'min_APPA':'Minimum average posterior probability','class_sizes':'Class counts','disqualified':'Disqualified',
 'appa':'Average posterior assignment probability','occ':'Odds of correct classification','mismatch_pp':'Class proportion difference (percentage points)',
 'pct_modal_unweighted':'Modal-assignment percentage','pct_model_unweighted':'Model-estimated class percentage',
 'pct_modal_weighted':'Weighted modal-assignment percentage','block':'Characteristic group','divergence':'Class divergence',
 'coef':'Coefficient','QM':'Moderator test statistic','QM_df':'Moderator degrees of freedom','R2':'Explained heterogeneity',
 'resid_I2':'Residual heterogeneity percentage','resid_tau2':'Residual between-study variance',
 'ci_low_bootstrap':'Bootstrap lower confidence limit','ci_high_bootstrap':'Bootstrap upper confidence limit',
 'ci_low_feldt':'Feldt lower confidence limit','ci_high_feldt':'Feldt upper confidence limit',
 'bound_low':'Lower observation bound','bound_high':'Upper observation bound','ic_se':'Interval-censored-model standard error',
 'mid_se':'Midpoint-comparison standard error','scale':'Scale','diff':'Difference','diff_z':'Difference test statistic',
 'direct':'Direct effect','indirect':'Indirect effect','te':'Total effect','pm':'Proportion mediated','kind':'Analysis type',
 'prop_direct':'Direct evidence proportion','dose_range':'Dose range','highest_dose':'Highest dose','ref_dose':'Reference dose',
 'referent_dose':'Reference dose','type':'Study type','effect_value':'Assumed effect','relative_difference_pct':'Relative difference percentage',
 'CS_Rsq':'Cox-Snell explained variation','Nag_Rsq':'Nagelkerke explained variation','Max_Rsq':'Maximum explained variation',
 'EPP':'Events per model parameter','Samp_size':'Sample size','id':'Analysis stratum','title':'Finding',
 'SE':'Standard error','F1':'Factor 1','PC1':'Principal component 1',
 'a_level':'First-exposure level','b_level':'Second-exposure level','is_reference':'Reference category'})
COUNTS.update({'n_modal':'Modal-assignment N','n_with_outcome':'Outcome present N','n_without_outcome':'Outcome absent N',
 'Samp_size':'Sample size'})
HEADERS.update({'level_estimate':'Level-change estimate','slope_estimate':'Slope-change estimate','person_time':'Person-time','rate_per_1000':'Event rate per thousand time units',
 'median_lo':'Median lower confidence limit','median_hi':'Median upper confidence limit',
 'rate_lo':'Rate lower confidence limit','rate_hi':'Rate upper confidence limit'})
# Audit hashes are not statistical columns; disclose every omission in the footer.
AUDIT={'model_spec_hash','naive_model_hash','td_model_hash'}


def plan(columns, data, metadata, module=None):
    """Return explicit source columns, headers, and formatter descriptors."""
    import content_gate as gate
    pairs={};used=set()
    for e,l,h,title in TRIPLES:
        if {e,l,h}<=set(columns) and not {e,l,h}&used:
            pairs[e]=(title,{'format':'effect_ci','columns':[e,l,h]});used.update((e,l,h))
    import re
    for c in columns:
        match=re.fullmatch(r's([0-9.]+)',c)
        if match and c+'_lo' in columns and c+'_hi' in columns:
            pairs[c]=('Survival at time '+match[1]+' (95% CI)',{'format':'effect_ci','columns':[c,c+'_lo',c+'_hi']});used.update((c,c+'_lo',c+'_hi'))
    selected=[];omitted=[]
    contextual={'k':{'latent-class':'Classes','corr-structure':'Factors','sample-size':'Groups','meta-engine':'Studies','dta-meta':'Studies','network-meta':'Studies','dose-response-meta':'Studies'}.get(module,'k')}
    if module=='dose-response-meta' and any(r.get('type')=='ir'for r in data):contextual['n_total']='Person-time or total participants (as reported)'
    for c in columns:
        if c in AUDIT:omitted.append(c);continue
        if c in pairs:selected.append((c,*pairs[c]));continue
        if c in used:continue
        title=metadata.get(c,{}).get('label') or contextual.get(c) or COUNTS.get(c) or HEADERS.get(c) or c
        if c not in metadata:
            import re
            match=re.fullmatch(r'(class|F|PC)_?(\d+)',c)
            if match:title={'class':'Class','F':'Factor','PC':'Principal component'}[match[1]]+' '+match[2]
            match=re.fullmatch(r'n_ps_(above|below|outside)_([0-9._]+)',c)
            if match:title='Scores '+match[1]+' '+match[2].replace('_',' to ')
        if c in P_VALUES:
            title={'p_adjusted':'Adjusted P value','p_wild_bootstrap':'Bootstrap P value','p_asymptotic':'Asymptotic P value'}.get(c,'P value' if c in ('p_value','p','P','P value','p-value','pval') else {'model1_p_value':'Model 1 P value','model2_p_value':'Model 2 P value','model3_p_value':'Model 3 P value','mi_p_value':'Imputed-analysis P value','cc_p_value':'Complete-case P value','level_p':'Level-change P value','slope_p':'Slope-change P value','absolute_p':'Absolute-difference P value','diff_p':'Difference P value','contrast_p':'Contrast P value','p_joint':'Joint P value','p_joint_both_equations':'Joint-equation P value','QM_p':'Moderator P value'}.get(c,HEADERS.get(c,c)))
            fmt='p_preformatted' if any(str(r.get(c,'')).startswith(('<','P '))for r in data) else 'p'
        elif c=='n_total' and module=='dose-response-meta' and any(r.get('type')=='ir'for r in data):fmt='number'
        elif c in COUNTS or c=='k':fmt='count'
        elif c in TEXT_COLUMNS:fmt='source_label'
        else:
            values=[r.get(c,'') for r in data if r.get(c,'') not in gate.MISSING]
            try:numeric=bool(values) and all(gate.numeric(v) is not None for v in values)
            except ValueError:numeric=False
            fmt='number' if numeric else 'source_label'
        if c in metadata and metadata[c]['unit']:title += ' ('+metadata[c]['unit']+')'
        selected.append((c,title,fmt))
    return selected,omitted
