// Coding-assisted verification of pinned observations and independent scientific invariants.
const assert=require('node:assert/strict'),fs=require('node:fs'),crypto=require('node:crypto'),cp=require('node:child_process'),path=require('node:path');
const root=path.resolve(__dirname,'..');const {inputBlob,...expected}=JSON.parse(fs.readFileSync(path.join(root,"research/ogle-likelihood-audit.json"),'utf8'));
const bytes=fs.readFileSync(path.join(root,"data/ogle-2023-blg-0100-phot.dat"));assert.equal(crypto.createHash('sha1').update('blob '+bytes.length+'\0').update(bytes).digest('hex'),inputBlob);
const actual=JSON.parse(cp.execFileSync(process.execPath,[path.join(root,"scripts/audit_ogle_likelihood.cjs")],{cwd:root,encoding:'utf8',maxBuffer:10*1024*1024}));
function compare(a,b,k){if(typeof a==='number'){const tol=k.endsWith('.t0Hjd')?1e-5:1e-6*Math.max(1e-12,Math.abs(b),Math.abs(a));assert.ok(Number.isFinite(a)&&Number.isFinite(b)&&Math.abs(a-b)<=tol,k+': '+a+' vs '+b);}else if(a&&typeof a==='object'){assert.deepEqual(Object.keys(a),Object.keys(b),k);for(const p of Object.keys(a))compare(a[p],b[p],k+'.'+p);}else assert.equal(a,b,k);}
compare(actual,expected,'result');
assert.equal(actual.n,360);assert.equal(actual.results.length,5);assert.equal(actual.results.at(-1).n,277);for(const r of actual.results){assert.ok(r.profileInterval[0]<=r.tE&&r.tE<=r.profileInterval[1]);assert.ok(r.u0>0&&r.score>0);assert.ok(r.tE>22&&r.tE<24);}assert.ok(Math.abs(actual.results[0].tE-actual.results[1].tE)<.1);
console.log('Pinned observations and numerical replay passed');
