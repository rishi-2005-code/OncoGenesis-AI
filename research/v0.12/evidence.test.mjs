import { test } from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { audit } from './evidence.mjs';
import { loadReports } from './run.mjs';

test('pinned committed reports reproduce the evidence audit',()=>{
 const {reports,manifest}=loadReports();
 const expected=JSON.parse(readFileSync(new URL('./results.json',import.meta.url),'utf8'));
 assert.deepEqual({...audit(reports),source_manifest:manifest},expected);
});
const cases=[
 ['changed internal error',r=>r.external.internal_pca_ridge.mae=2],
 ['impossible scored pair count',r=>r.external.cross_assay.scored_pairs=99999],
 ['invalid source group split',r=>r.longitudinal.proposed_group_holdout_plan[0].training_trajectories=0],
 ['changed control mean',r=>r.controls.control_validation.experiment_macro_logistic_mae=0],
 ['mismatched recovery fingerprint',r=>r.external.input_fingerprints['OmicsExpressionProteinCodingGenesTPMLogp1.csv']='bad']
];
for(const [name,mutate] of cases)test('reject '+name,()=>{
 const {reports}=loadReports();mutate(reports);
 assert.throws(()=>audit(reports),/Evidence consistency failure/);
});
