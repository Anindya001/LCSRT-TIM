// Actual sodium-record validation. Requires Node.js and Python 3 (stdlib only).
// Run from repository root: node validation/actual_sodium.js > actual_sodium_results.json
const fs = require('fs');
const cp = require('child_process');
const crypto = require('crypto');
const bytes = cp.execFileSync('python', ['-c', "import lzma; import sys; sys.stdout.buffer.write(lzma.open('data/samples.csv.xz','rb').read())"], {maxBuffer: 16*1024*1024});
if (crypto.createHash('sha256').update(bytes).digest('hex') !== 'de2faf0ef9511542b23cd5d3891c4ddcb4cb9d6925762842c8d63f8e2eac4b9e') throw Error('Archive SHA-256 mismatch');
const rows = bytes.toString('utf8').split(/\\r?\\n/).filter(x => x.startsWith('SODIUM-'));
const channel = fs.readFileSync('data/channel.csv','utf8').trim().split(/\\r?\\n/).slice(1).map(x=>x.split(','));
function actualValidation(rows,channel){
const groups={};for(let row of rows){let [id,source,t,y]=row.split(",");if(+t<=3.5)(groups[id]??=[]).push([+t,+y]);}
const dot=(a,b)=>{let x=0;for(let i=0;i<a.length;i++)x+=a[i]*b[i];return x},norm=a=>Math.sqrt(dot(a,a)),mean=a=>a.reduce((a,x)=>a+x,0)/a.length,cent=a=>{let m=mean(a);return a.map(x=>x-m)},sub=(a,b,k)=>a.map((x,i)=>x-k*b[i]),unit=a=>{let d=norm(a);return a.map(x=>x/d)},project=(a,bs)=>{for(let b of bs)a=sub(a,b,dot(a,b));return a},cdf=x=>{let a=Math.abs(x),t=1/(1+.2316419*a),p=1-Math.exp(-a*a/2)/Math.sqrt(2*Math.PI)*t*(.31938153+t*(-.356563782+t*(1.781477937+t*(-1.821255978+t*1.330274429))));return x>=0?p:1-p};
let seed=20261216,state=seed>>>0,spare=null;const U=()=>{state=(Math.imul(1664525,state)+1013904223)>>>0;return(state+.5)/4294967296};function N(){if(spare!==null){let a=spare;spare=null;return a}let r=Math.sqrt(-2*Math.log(U())),a=2*Math.PI*U();spare=r*Math.sin(a);return r*Math.cos(a)}
const ratios=[.02,.1,.25,.5,.8,.95],searchRatios=Array.from({length:53},(_,i)=>.02+.96*i/52),z=1.64485362695147,critLocal=3.3068849707884613+.8416212335729143,nc=1000,ne=1000;
let records=[],power=[];
for(let [id,data] of Object.entries(groups)){
let t=data.map(r=>r[0]-data[0][0]),y=data.map(r=>r[1]),n=y.length,dt=(t[n-1]-t[0])/(n-1),freq=+channel.find(r=>r[0]===id)[4],exp=tau=>t.map(x=>Math.exp(-x/tau));
let constant=unit(t.map(()=>1)),toneBasis=[constant];for(let trig of [Math.sin,Math.cos])toneBasis.push(unit(project(t.map(x=>trig(2*Math.PI*freq*x)),toneBasis)));
function fitAt(y,tau,bs){let ec=project(exp(tau),bs),yc=project(y,bs),A=Math.max(0,dot(yc,ec)/dot(ec,ec)),r=sub(yc,ec,A),mu=sub(y,r,1);return {tau,A,mu,r,rss:dot(r,r)}}
function closest(y,bs){let lo=.001,hi=5,grid=Array.from({length:241},(_,i)=>lo*(hi/lo)**(i/240)),v=grid.map(q=>fitAt(y,q,bs)),j=v.reduce((k,x,i)=>x.rss<v[k].rss?i:k,0),a=grid[Math.max(0,j-1)],b=grid[Math.min(240,j+1)];for(let k=0;k<55;k++){let p=a+(b-a)/3,q=b-(b-a)/3;if(fitAt(y,p,bs).rss<fitAt(y,q,bs).rss)b=q;else a=p}let f=fitAt(y,(a+b)/2,bs);return f.rss<v[j].rss?f:v[j]}
let raw=closest(y,[constant]),tone=closest(y,toneBasis),sigma=Math.sqrt(raw.rss/(n-3)),st=Math.sqrt(tone.rss/(n-5));
function threshold(fit,bs,s){let e=unit(project(exp(fit.tau),bs)),der=unit(project(t.map(x=>x*Math.exp(-x/fit.tau)),[...bs,e])),f=project(exp(fit.tau*.1),[...bs,e,der]);return critLocal*s/norm(f)}
let aRaw=threshold(raw,[constant],sigma),aToneSame=threshold(raw,toneBasis,sigma),aToneReduced=threshold(raw,toneBasis,st),aToneRefit=threshold(tone,toneBasis,st);
if(aToneSame+1e-10<aRaw)throw Error("Nuisance monotonicity failed");
let resid=cent(raw.r),lag=dot(resid.slice(1),resid.slice(0,-1))/dot(resid.slice(0,-1),resid.slice(0,-1));
let grid=Array.from({length:121},(_,i)=>.025*(2/.025)**(i/120));
let bank=grid.map(tau=>{let e=unit(cent(exp(tau))),der=unit(project(t.map(x=>x*Math.exp(-x/tau)),[constant,e])),q=searchRatios.map(b=>unit(project(exp(tau*b),[constant,e,der])));return {e,q}});
function score(y){let yy=cent(y),best=-1,j=0;for(let i=0;i<bank.length;i++){let v=Math.max(0,dot(yy,bank[i].e));if(v>best){best=v;j=i}}let m=0;for(let q of bank[j].q)m=Math.max(m,Math.abs(dot(yy,q)/sigma));return m}
function sample(mu,kind){if(kind==="gaussian")return mu.map(x=>x+sigma*N());let res=[];while(res.length<n){let start=Math.floor(U()*n);for(let j=0;j<5&&res.length<n;j++)res.push(resid[(start+j)%n])}return mu.map((x,i)=>x+res[i])}
function critical(kind){let a=Array.from({length:nc},()=>score(sample(raw.mu,kind))).sort((a,b)=>a-b);return a[Math.ceil(.95*nc)-1]}
function rate(mu,kind,c){let k=0;for(let j=0;j<ne;j++)if(score(sample(mu,kind))>c)k++;return k/ne}
let cg=critical("gaussian"),cb=critical("block5"),ng=rate(raw.mu,"gaussian",cg),nb=rate(raw.mu,"block5",cb),obs=score(y);
records.push({id,n,dt_ms:dt*1000,tau_raw_ms:raw.tau*1000,tau_tone_ms:tone.tau*1000,first_slow_K:raw.A,raw_sd_K:sigma,tone_sd_K:st,lag1:lag,threshold_raw_K:aRaw,threshold_tone_same_sd_K:aToneSame,threshold_tone_reduced_sd_K:aToneReduced,threshold_tone_refit_K:aToneRefit,gaussian_null_rate:ng,block5_null_rate:nb,observed_score:obs,gaussian_critical:cg,block5_critical:cb,observed_exceeds_block5:obs>cb});
for(let beta of ratios){
let tf=raw.tau*beta,assumedDelay=dt,fast0=2,fast=fast0*Math.exp(-assumedDelay/tf),mu=raw.mu.map((v,i)=>v+fast*Math.exp(-t[i]/tf)),w=closest(mu,[constant]),d=Math.sqrt(w.rss)/sigma,upper=cdf(d-z),gp=rate(mu,"gaussian",cg),bp=rate(mu,"block5",cb);
power.push({id,beta,fast_ms:tf*1000,assumed_delay_ms:dt*1000,cutoff_fast_K:fast0,first_fast_K:fast,witness_distance:d,gaussian_power_upper:upper,gaussian_detector_power:gp,block5_detector_power:bp});
}
}
function median(a){let s=a.slice().sort((a,b)=>a-b),n=s.length;return (s[Math.floor((n-1)/2)]+s[Math.ceil((n-1)/2)])/2}
function range(a){return [Math.min(...a),Math.max(...a)]}
const summary=ratios.map(beta=>{let a=power.filter(r=>r.beta===beta);return {beta,upper_median:median(a.map(r=>r.gaussian_power_upper)),upper_range:range(a.map(r=>r.gaussian_power_upper)),below_80_count:a.filter(r=>r.gaussian_power_upper<.8).length,gaussian_power_median:median(a.map(r=>r.gaussian_detector_power)),block5_power_median:median(a.map(r=>r.block5_detector_power)),block5_power_range:range(a.map(r=>r.block5_detector_power))}});
return {seed,n_records:records.length,n_samples:records.reduce((s,x)=>s+x.n,0),calibration_trials_per_record_per_noise:nc,evaluation_trials_per_record_per_ratio_per_noise:ne,records,power,summary,limits:"Actual archived timestamps and temperatures; 3.5 s logged-time window. Fit one exponential plus baseline, estimate SD from residuals. Inject hypothetical 2 K cut-off fast mode; assumed one-average-sample delay; slow amplitude is fitted first-sample amplitude. Gaussian bounds assume known covariance equal to plug-in IID estimate; block bootstrap is empirical sensitivity only. Calibration conditional on fitted nominal null, not uniform over continuous family. Observed score not a physical identification. Circular block length five; 53 ratios, discrete refit grid. No new measurements."}
}
console.log(JSON.stringify(actualValidation(rows, channel), null, 2));
