import {readFileSync,writeFileSync} from 'node:fs';
import {render} from './studio.mjs';
const q=JSON.parse(readFileSync(new URL('./results.json',import.meta.url),'utf8'));
const p=JSON.parse(readFileSync(new URL('../v0.15/results.json',import.meta.url),'utf8'));
writeFileSync(process.argv[2]||'/tmp/oncogenesis-studio.html',render(q,p));
