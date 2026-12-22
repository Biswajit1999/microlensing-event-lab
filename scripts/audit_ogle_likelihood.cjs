// OGLE-2023-BLG-0100: unblended PSPL likelihood-space sensitivity.
// Run: node scripts/audit_ogle_likelihood.cjs
// Source: data/ogle-2023-blg-0100-phot.dat, Git blob b62060bb241925cc225a7b6c742e3bfada9cee8a.
// Official OGLE EWS https://ogle.astrouw.edu.pl/ogle4/ews/2023/blg-0100.html;
// literature checked 2026-12-22, PSPL flux likelihood doi:10.3847/1538-4357/ad94e7.
// Compare Gaussian magnitude errors against the first-order propagated Gaussian flux
// approximation, both with an unblended PSPL and analytically profiled normalization.
// Fixed, illustrative magnitude floors 0.02/0.04 mag and seeing<=6 px sensitivity.
// Grid conditional profile interval at delta chi-square<=1, 0.25 d resolution; not a
// complete uncertainty model. Raw chi-square in different likelihood spaces is not
// a likelihood-ratio comparison. No parallax, blending, or correlated noise inference.
// Coding assistance; five numerical checks executed, including noiseless recovery.
function analyze(text){
 const rows=text.trim().split(/\r?\n/).map(l=>l.trim().split(/\s+/).map(Number)).filter(x=>x.length===5&&x.every(Number.isFinite)&&x[2]>0);
 function mag(u){return (u*u+2)/(u*Math.sqrt(u*u+4))}
 function profile(data,p,mode,floor){const [t0,te,u0]=[p[0],Math.exp(p[1]),Math.exp(p[2])];if(t0< -20||t0>20||te<.5||te>300||u0<.01||u0>3)return {score:1e99};let W=0,Y=0;const d=[];for(const [t,m,e] of data){const amp=mag(Math.hypot(u0,(t-2460000-t0)/te));const sigma=Math.hypot(e,floor);if(mode==="flux"){const f=10**(-.4*(m-18.669)),err=f*Math.LN10*.4*sigma,w=1/(err*err);W+=w*amp*amp;Y+=w*amp*f;d.push([f,amp,err])}else{const v=m+2.5*Math.log10(amp),w=1/(sigma*sigma);W+=w;Y+=w*v;d.push([v,1,sigma])}}
 const offset=Y/W;return {score:d.reduce((s,[v,x,e])=>s+((v-x*offset)/e)**2,0),offset,t0Hjd:t0+2460000,tE:te,u0}
 }
 function optimize(data,mode,floor,fixedTe=null){
  let best=null;for(const start of [[0,24,.3],[2,15,.5],[-2,40,.15]]){
    let p=[start[0],Math.log(fixedTe??start[1]),Math.log(start[2])],s=profile(data,p,mode,floor).score,steps=[1,.25,.25];
    for(let i=0;i<1500;i++){
      let q=p,qs=s;for(let a=0;a<3;a++){if(a===1&&fixedTe!==null)continue;for(const sign of [-1,1]){const c=[...p];c[a]+=sign*steps[a];const sc=profile(data,c,mode,floor).score;if(sc<qs){q=c;qs=sc}}}
      if(qs<s){p=q;s=qs}else{steps=steps.map(v=>v*.5);if(Math.max(...steps)<1e-6)break}
    }
    const v=profile(data,p,mode,floor);if(!best||v.score<best.score)best=v;
  }return best
 }
 function scenario(data,mode,floor){
  const fit=optimize(data,mode,floor);
  // profile tE around best; grid step 0.25 d; conditional delta-chi-square=1.
  const grid=[];for(let i=-40;i<=40;i++){const te=fit.tE+i*.25;if(te>.5)grid.push({te,delta:optimize(data,mode,floor,te).score-fit.score})}
  const allowed=grid.filter(p=>p.delta<=1);
  return {mode,floor,n:data.length,...fit,reducedChi:fit.score/(data.length-4),profileInterval:[allowed[0]?.te??null,allowed[allowed.length-1]?.te??null],profileStep:.25}
 }
 const checks=[];const assert=(ok,n)=>{if(!ok)throw Error(n);checks.push(n)};
 assert(rows.length===360,"retained OGLE row count");
 assert(Math.abs(mag(1)-3/Math.sqrt(5))<1e-12,"analytic magnification");
 const synth=Array.from({length:60},(_,i)=>{const t=2460000+(i-30)*2,A=mag(Math.hypot(.3,(t-2460001)/24));return [t,18.669-2.5*Math.log10(A),.03,5,400]});
 const sf=optimize(synth,"mag",0);assert(Math.abs(sf.tE-24)<.01&&Math.abs(sf.u0-.3)<.001,"noiseless PSPL parameter recovery");
 const results=[scenario(rows,"flux",0),scenario(rows,"mag",0),scenario(rows,"mag",.02),scenario(rows,"mag",.04),scenario(rows.filter(x=>x[3]<=6),"mag",0)];
 assert(results.every(x=>Number.isFinite(x.score)&&x.profileInterval[0]!==null),"finite profiles");
 assert(results[0].tE>15&&results[0].tE<35,"known-event timescale sanity");
 return {n:rows.length,checks,results}
}
if(require.main===module)console.log(JSON.stringify(analyze(require("node:fs").readFileSync(require("node:path").join(__dirname,"../data/ogle-2023-blg-0100-phot.dat"),"utf8")),null,2));
module.exports={analyze};
