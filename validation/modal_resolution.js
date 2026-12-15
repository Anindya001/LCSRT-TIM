// Reproduce synthetic modal-resolution validation with Node.js (no dependencies).
// Run: node validation/modal_resolution.js > modal_resolution_results.json
function validate(){
  const seed=20261215;let state=seed>>>0;const U=()=>{state=(Math.imul(1664525,state)+1013904223)>>>0;return(state+.5)/4294967296};
  let spare=null;function N(){if(spare!==null){let a=spare;spare=null;return a}let r=Math.sqrt(-2*Math.log(U())),a=2*Math.PI*U();spare=r*Math.sin(a);return r*Math.cos(a)}
  const dot=(a,b)=>{let s=0;for(let i=0;i<a.length;i++)s+=a[i]*b[i];return s}, norm=a=>Math.sqrt(dot(a,a)), mean=a=>a.reduce((s,x)=>s+x,0)/a.length, cent=a=>{let m=mean(a);return a.map(x=>x-m)}, unit=a=>{let n=norm(a);return a.map(x=>x/n)}, sub=(a,b,k)=>a.map((x,i)=>x-k*b[i]), cdf=x=>{let a=Math.abs(x),t=1/(1+.2316419*a),p=1-Math.exp(-a*a/2)/Math.sqrt(2*Math.PI)*t*(.31938153+t*(-.356563782+t*(1.781477937+t*(-1.821255978+t*1.330274429))));return x>=0?p:1-p};
  const z=1.64485362695147,z80=0.8416212335729143,dt=.0312,ts=.25267045021487905,delay=.0312,n=113,t=Array.from({length:n},(_,i)=>i*dt);
  // SODIUM-160 archived channel residual SD and residual reduction; raw SD inferred assuming RSS reduction and identical divisor.
  const post=.08528775714398315,reduction=.5594269934328532,sigma=post/Math.sqrt(1-reduction);
  const expo=(tau)=>t.map(x=>Math.exp(-x/tau));
  function fit(y,tau){let e=expo(tau),ec=cent(e),yc=cent(y),A=Math.max(0,dot(yc,ec)/dot(ec,ec)),b=mean(y)-A*mean(e),mu=e.map(x=>b+A*x);return {tau,A,b,mu,d:norm(sub(y,mu,1))/sigma}}
  // Dense scan plus golden-section refinement: feasible witness, not certified global optimum.
  function closest(y){let grid=Array.from({length:401},(_,i)=>.0078*(35/.0078)**(i/400)),v=grid.map(q=>fit(y,q)),j=v.reduce((k,x,i)=>x.d<v[k].d?i:k,0),a=grid[Math.max(0,j-1)],b=grid[Math.min(400,j+1)];for(let k=0;k<55;k++){let p=a+(b-a)/3,q=b-(b-a)/3;if(fit(y,p).d<fit(y,q).d)b=q;else a=p}let f=fit(y,(a+b)/2);return f.d<v[j].d?f:v[j]}
  function synth(beta,amp,dd=delay){let tf=ts*beta,As=5*Math.exp(-dd/ts),Af=amp*Math.exp(-dd/tf),ls=1/ts,lf=1/tf,A=As+Af,lb=(As*ls+Af*lf)/A,mu=t.map(x=>As*Math.exp(-ls*x)+Af*Math.exp(-lf*x)),explicit=t.map(x=>A*Math.exp(-lb*x)),r=sub(mu,explicit,1),bound=t.map(x=>As*Af/(2*A)*(lf-ls)**2*x*x*Math.exp(-ls*x));return {mu,explicit,r,bound,As,Af,tf}}
  // Analytical stress over multiple ratios, amplitudes, sampling delays; per-sample Jensen bound.
  let checks=0,violations=0,maxViolation=0;for(let i=0;i<1000;i++){let beta=.01+.989*U(),amp=.005+5*U(),dd=.08*U(),s=synth(beta,amp,dd);for(let k=0;k<n;k++){let err=Math.max(-s.r[k],s.r[k]-s.bound[k]);maxViolation=Math.max(maxViolation,err);if(err>1e-10)violations++;checks++}}
  // Positive amplitude one-mode least squares on a fixed dense log grid, with nuisance projected scores.
  const rates=Array.from({length:161},(_,i)=>.0078*(35/.0078)**(i/160));
  const ratios=Array.from({length:53},(_,i)=>.02+.96*i/52);
  const bank=rates.map(tau=>{let e=unit(cent(expo(tau))),der=cent(t.map(x=>x*Math.exp(-x/tau)));der=unit(sub(der,e,dot(der,e)));let q=ratios.map(beta=>{let f=cent(expo(tau*beta));f=sub(f,e,dot(f,e));f=sub(f,der,dot(f,der));return unit(f)});return {e,q}});
  function score(y){let yy=cent(y),best=-1,j=0;for(let i=0;i<bank.length;i++){let x=Math.max(0,dot(yy,bank[i].e));if(x>best){best=x;j=i}}let m=0;for(const q of bank[j].q)m=Math.max(m,Math.abs(dot(yy,q)/sigma));return m}
  const noise=mu=>mu.map(x=>x+sigma*N()),quant=(a,p)=>a.sort((x,y)=>x-y)[Math.ceil(p*a.length)-1];
  const wilson=(k,n)=>{let p=k/n,q=1.95996398454,d=1+q*q/n,c=(p+q*q/(2*n))/d,h=q*Math.sqrt(p*(1-p)/n+q*q/(4*n*n))/d;return [c-h,c+h]};
  const cases=[.02,.1,.25,.5,.8,.95].map(beta=>{let s=synth(beta,2),w=closest(s.mu);return {beta,s,w}});
  const nc=1500,ne=3000,np=30000;
  // Calibrate on witness means and nominal single exponential; separate evaluation RNG draws.
  const nulls=[expo(ts).map(v=>5*Math.exp(-delay/ts)*v),...cases.map(c=>c.w.mu)];
  const critical=Math.max(...nulls.map(mu=>quant(Array.from({length:nc},()=>score(noise(mu))),.96)));
  let nullResults=nulls.map(mu=>{let k=0;for(let i=0;i<ne;i++)if(score(noise(mu))>critical)k++;return {rate:k/ne,ci:wilson(k,ne)}});
  let results=cases.map(({beta,s,w},j)=>{let d=w.d,explicit=norm(s.r)/sigma,analytic=norm(s.bound)/sigma,upper=cdf(d-z),kp=0,kn=0,ka=0;for(let i=0;i<np;i++){if(N()>z)kn++;if(N()+d>z)kp++}for(let i=0;i<ne;i++)if(score(noise(s.mu))>critical)ka++;return {beta,fast_ms:1000*s.tf,cutoff_fast_K:2,first_fast_K:s.Af,witness_tau_ms:w.tau*1000,d_witness:d,d_explicit:explicit,d_analytic:analytic,power_upper:upper,np_power:kp/np,np_ci:wilson(kp,np),np_null:kn/np,score_power:ka/ne,score_ci:wilson(ka,ne),score_null:nullResults[j+1].rate,score_null_ci:nullResults[j+1].ci,order_ok:d<=explicit+1e-7&&explicit<=analytic+1e-7}});
  // At fixed covariance, adding tone columns cannot improve information; compare same nominal grid.
  let es=unit(cent(expo(ts))),ds=cent(t.map(x=>x*Math.exp(-x/ts)));ds=unit(sub(ds,es,dot(ds,es)));let ff=cent(expo(ts*.1));ff=sub(ff,es,dot(ff,es));ff=sub(ff,ds,dot(ff,ds));let basis=[es,ds];for(let trig of [Math.sin,Math.cos]){let q=cent(t.map(x=>trig(2*Math.PI*13.983802378634032*x)));for(let e of basis)q=sub(q,e,dot(q,e));basis.push(unit(q))}
  let tone=ff.slice();for(let q of basis.slice(2))tone=sub(tone,q,dot(tone,q));let crit=3.3068849707884613+z80;let toneCheck={raw_sigma_K:sigma,tone_sigma_K:post,noise_ratio:post/sigma,raw_threshold_K:crit*sigma/norm(ff),tone_fixed_sigma_threshold_K:crit*sigma/norm(tone),tone_reduced_sigma_threshold_K:crit*post/norm(tone),archived_raw_threshold_K:.802420535267099,archived_tone_threshold_K:.5405114718687893};
  // Empirical asymptotic slope of witness distance squared for close poles (stable interval).
  let asym=[.02,.01,.005,.0025].map(e=>({gap:e,d:closest(synth(1-e,2).mu).d}));let slope=Math.log((asym[0].d/asym[3].d)**2)/Math.log(asym[0].gap/asym[3].gap);
  const report={seed,grid:{n,dt_s:dt,slow_s:ts,assumed_delay_s:delay,sigma_K:sigma,slow_cutoff_K:5,fast_cutoff_K:2},checks,violations,maxViolation,calibration:{n_per_null:nc,quantile:.96,critical,independent_n_per_null:ne,nominal_null:nullResults[0],max_evaluation_null:Math.max(...nullResults.map(x=>x.rate)),note:"Calibration over seven specified null means; not uniform over continuous null family."},np_trials:np,results,toneCheck,asym,slope,limitations:"Synthetic Gaussian transient on representative uniform SODIUM-160 grid, not raw-record reanalysis. Feasible one-mode witness yields rigorous upper bound, not certified exact minimum. NP tests are simple-hypothesis oracle checks; refitted score test is grid approximation and finite-null calibrated only."};return report
}
console.log(JSON.stringify(validate(), null, 2));
