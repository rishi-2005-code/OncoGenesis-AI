// Research-only aggregate evidence audit; no raw-data modelling.
export function audit(r){
 const checks=[];
 const check=(name,ok)=>{checks.push({name,passed:!!ok});if(!ok)throw new Error("Evidence consistency failure: "+name);};
 const sum=a=>a.reduce((s,v)=>s+v,0);
 const avg=a=>sum(a)/a.length;
 const near=(a,b)=>Number.isFinite(a)&&Number.isFinite(b)&&Math.abs(a-b)<1e-10;
 const count=x=>Number.isSafeInteger(x)&&x>=0;
 const range=(x,lo,hi)=>Number.isFinite(x)&&x>=lo&&x<=hi;
 const {internal:i,coverage:c,controls:t,lincs:l,recovery:d,external:e,longitudinal:g}=r;
 const a=e.cross_assay, p=i.models.pca5_ridge, base=i.models.median;
 check("internal prediction count continuity",i.evaluated_pairs===e.internal_predictions&&i.evaluated_pairs<=i.usable_pairs);
 check("internal error continuity",near(p.mae,e.internal_pca_ridge.mae)&&near(p.delta_vs_median,base.mae-p.mae)&&near(p.delta_vs_median,e.internal_pca_ridge.delta_vs_median));
 check("internal interval continuity",p.conditional_cluster_ci95.length===2&&p.conditional_cluster_ci95.every((v,j)=>near(v,e.internal_pca_ridge.conditional_cluster_ci95[j]))&&p.conditional_cluster_ci95[0]<=p.delta_vs_median&&p.conditional_cluster_ci95[1]>=p.delta_vs_median);
 check("cross-assay coverage bounds",[a.matched_pairs,a.scored_pairs,a.models,a.patient_groups,a.matched_compound_ids,a.scored_compounds,a.compounds_with_higher_correlation].every(count)&&a.scored_pairs<=a.matched_pairs&&a.scored_compounds<=a.matched_compound_ids&&a.compounds_with_higher_correlation<=a.scored_compounds&&a.patient_groups<=a.models);
 check("cross-assay correlation bounds",["median_spearman","mean_spearman"].every(k=>["pca5_ridge","median","LN_IC50"].every(m=>range(a[k][m],-1,1)))&&range(a.median_paired_delta_vs_fold_median,-2,2));
 check("structure metadata continuity",d.chemical_metadata.resolved_batch_ids===e.chemical_coverage.resolved_batches&&d.chemical_metadata.exact_full_inchikey_pairs===e.chemical_coverage.exact_key_pairs&&d.chemical_metadata.unambiguous_one_to_one_pairs===e.chemical_coverage.one_to_one_pairs);
 check("recovered input fingerprint continuity",Object.entries(d.inputs).every(([k,v])=>v.matches_prior===true&&e.input_fingerprints[k.replace("(1)","")]===v.sha256));
 check("genomic coverage continuity",c.genomics.expression_profiles===e.genomic_coverage.expression_models&&c.genomics.gene_features===e.genomic_coverage.expression_genes&&d.genomic_coverage.shared_expression_crispr_models===e.genomic_coverage.shared_models&&d.genomic_coverage.shared_breast_lineage_models===e.genomic_coverage.shared_breast_models);
 check("longitudinal counts continuity",g.trajectories===c.longitudinal.original_trajectories&&g.eligible_trajectories===c.longitudinal.eligible_trajectories&&g.trajectories-g.eligible_trajectories===c.longitudinal.excluded_trajectories&&sum(Object.values(g.group_counts))===g.eligible_trajectories&&sum(Object.values(c.longitudinal.by_cell_line))===g.eligible_trajectories);
 check("longitudinal source continuity",g.archive_sha256===t.archive_sha256&&g.raw_source_groups===t.raw_experiments&&g.processed_workbooks===t.processed_workbooks);
 check("longitudinal numerical correspondence bounds",range(g.points_equal_to_any_raw_well_at_same_time,0,g.observations)&&range(g.trajectories_matching_any_single_raw_well,0,g.trajectories));
 const plan=g.proposed_group_holdout_plan,groups=Object.keys(g.group_counts);
 check("longitudinal split accounting",plan.length===groups.length&&new Set(plan.map(f=>f.held_out)).size===groups.length&&plan.every(f=>groups.includes(f.held_out)&&f.held_out_trajectories===g.group_counts[f.held_out]&&f.training_trajectories+f.held_out_trajectories===g.eligible_trajectories));
 check("LINCS inventory row accounting",l.files.length===7&&l.files.every(f=>[f.data_rows,f.finite_gr_rows,f.missing_identifier_rows].every(count)&&f.finite_gr_rows<=f.data_rows&&f.missing_identifier_rows<=f.data_rows));
 const folds=t.control_validation.folds,ids=folds.map(f=>f.held_out);
 check("control group separation declarations",folds.length===3&&new Set(ids).size===3&&folds.every(f=>f.training_groups.length===ids.length-1&&new Set(f.training_groups).size===ids.length-1&&f.training_groups.every(g=>g!==f.held_out&&ids.includes(g))&&count(f.replicates)&&f.replicates>0));
 check("control reported means",near(avg(folds.map(f=>f.logistic_macro_mae)),t.control_validation.experiment_macro_logistic_mae)&&near(avg(folds.map(f=>f.persistence_macro_mae)),t.control_validation.experiment_macro_persistence_mae));
 const deltas=folds.map(f=>({experiment:f.held_out,baseline_minus_logistic:f.persistence_macro_mae-f.logistic_macro_mae}));
 const sensitivity=deltas.map(x=>({excluded_from_summary:x.experiment,mean_difference:avg(deltas.filter(y=>y.experiment!==x.experiment).map(y=>y.baseline_minus_logistic))}));
 return {status:"committed_aggregate_evidence_audit_only",checks,
 internal:{relative_mae_reduction:1-p.mae/base.mae,conditional_interval:p.conditional_cluster_ci95,interval_includes_zero:p.conditional_cluster_ci95[0]<=0&&p.conditional_cluster_ci95[1]>=0},
 controls:{groups:folds.length,replicates:sum(folds.map(f=>f.replicates)),fold_differences:deltas,mean_difference:avg(deltas.map(x=>x.baseline_minus_logistic)),groups_improved:deltas.filter(x=>x.baseline_minus_logistic>0).length,leave_one_group_out_summary_sensitivity:sensitivity,interpretation:"Descriptive sensitivity of already fitted fold summaries, not a refit, confidence interval or independent validation."},
 cross_assay:{scored_compounds:a.scored_compounds,scored_pairs:a.scored_pairs,models:a.models,median_correlations:a.median_spearman,higher_correlation_count:a.compounds_with_higher_correlation,confidence_interval:null,reason:"Aggregate summaries do not preserve paired cell/compound observations or their dependence; uncertainty is not estimable from these summaries alone."},
 lincs:{rows:sum(l.files.map(f=>f.data_rows)),finite:sum(l.files.map(f=>f.finite_gr_rows)),missing_identifiers:sum(l.files.map(f=>f.missing_identifier_rows))},
 limitations:"Consistency of existing committed summaries only. No new raw-data run, new model training, independent scientific verification or therapeutic inference."};
}
