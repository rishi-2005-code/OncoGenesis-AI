import { readFileSync } from 'node:fs';
import { createHash } from 'node:crypto';
import { fileURLToPath } from 'node:url';
import { resolve } from 'node:path';
import { audit } from './evidence.mjs';

const root=fileURLToPath(new URL('../../',import.meta.url));
export function loadReports(){
 const manifest=JSON.parse(readFileSync(resolve(root,'research/v0.12/manifest.json'),'utf8'));
 const reports={};
 for(const [key,{path,git_blob}] of Object.entries(manifest.reports)){
   const bytes=readFileSync(resolve(root,path));
   const hash=createHash('sha1').update(Buffer.from('blob '+bytes.length+'\0')).update(bytes).digest('hex');
   if(hash!==git_blob)throw new Error('Historical report changed: '+path);
   reports[key]=JSON.parse(bytes.toString('utf8'));
 }
 return {reports,manifest};
}
if(process.argv[1]&&resolve(process.argv[1])===fileURLToPath(import.meta.url)){
 const {reports,manifest}=loadReports();
 console.log(JSON.stringify({...audit(reports),source_manifest:manifest},null,2));
}
