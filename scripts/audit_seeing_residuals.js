"use strict";
// Audit the existing OGLE PSPL residuals by observing conditions and event phase.
function audit(data){
 const rows=data.observations;
 if(rows.length!==data.event.n_observations||rows.some(r=>!Number.isFinite(r.day)||!Number.isFinite(r.seeing_px)||r.seeing_px<=0||!Number.isFinite(r.standardised_residual)))throw Error("Invalid input");
 const median=a=>{const b=[...a].sort((x,y)=>x-y);let i=Math.floor(b.length/2);return b.length%2?b[i]:(b[i-1]+b[i])/2};
 const stats=a=>{if(!a.length)return {n:0};const v=a.map(r=>r.standardised_residual);return {n:v.length,median:median(v),median_abs:median(v.map(Math.abs)),rms:Math.sqrt(v.reduce((s,x)=>s+x*x,0)/v.length),outliers:v.filter(x=>Math.abs(x)>3).length}};
 const baseline=rows.filter(r=>Math.abs(r.day)>90),peak=rows.filter(r=>Math.abs(r.day)<=90);
 const cut=median(baseline.map(r=>r.seeing_px));
 const bins=[["baseline",baseline],["event_window",peak]].map(([name,a])=>({name,all:stats(a),seeing_at_or_below_baseline_median:stats(a.filter(r=>r.seeing_px<=cut)),seeing_above_baseline_median:stats(a.filter(r=>r.seeing_px>cut))}));
 return {event:data.event.name,source:"data/ogle-2023-blg-0100-fit.json",source_sha256:data.provenance.source_sha256,baseline_abs_day_gt:90,baseline_median_seeing_px:cut,bins,scope:"Exploratory residual audit of a fixed blended fit; no refitting, no independent photometry, no causal seeing claim. Rounded stored residuals, correlated visits and time-dependent observing conditions limit interpretation."};
}
module.exports=audit;
if(require.main===module){const fs=require("node:fs"),path=require("node:path");const root=path.resolve(__dirname,"..");const data=JSON.parse(fs.readFileSync(path.join(root,"data/ogle-2023-blg-0100-fit.json"),"utf8"));console.log(JSON.stringify(audit(data),null,2));}
