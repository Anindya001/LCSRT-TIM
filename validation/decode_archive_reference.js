// Independent LZMA2 decoder for this single-block XZ archive; actual validation uses standard Python lzma with SHA-256.
function decodeXZ(s){
const abc="ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/",map=new Int16Array(128).fill(-1);for(let i=0;i<64;i++)map[abc.charCodeAt(i)]=i;
let b=new Uint8Array(Math.ceil(s.length*3/4)),j=0,acc=0,bits=0;for(let i=0;i<s.length;i++){let x=map[s.charCodeAt(i)];if(x===undefined||x<0)continue;acc=(acc<<6)|x;bits+=6;if(bits>=8){bits-=8;b[j++]=(acc>>>bits)&255}}
b=b.subarray(0,j);if(b[0]!==253||b[1]!==55||b[2]!==122)throw Error("XZ signature");
let p=12,header=(b[p]+1)*4;p+=header;
let out=new Uint8Array(16000000),pos=0,dictStart=0,lc=3,lp=0,pb=2,state=0,reps=[0,0,0,0],P;
const arr=n=>new Uint16Array(n).fill(1024);
function reset(){state=0;reps=[0,0,0,0];P={match:arr(12*16),rep:arr(12),g0:arr(12),g1:arr(12),g2:arr(12),rep0long:arr(12*16),literal:arr(0x300<<(lc+lp)),slot:arr(4*64),dist:arr(114),align:arr(16),len:[arr(2),arr(16*8),arr(16*8),arr(256)],rlen:[arr(2),arr(16*8),arr(16*8),arr(256)]};}
reset();
while(true){let c=b[p++];if(c===0)break;if(c<128){if(c!==1&&c!==2)throw Error("control "+c);let n=(b[p++]<<8|b[p++])+1;if(c===1)dictStart=pos;out.set(b.subarray(p,p+n),pos);pos+=n;p+=n;continue;}
let usize=((c&31)<<16|b[p++]<<8|b[p++])+1,csize=(b[p++]<<8|b[p++])+1;
if(c>=224)dictStart=pos;if(c>=192){let prop=b[p++];lc=prop%9;prop=Math.floor(prop/9);lp=prop%5;pb=Math.floor(prop/5);}
if(c>=160)reset();
let end=p+csize,target=pos+usize,range=0xffffffff,code=0;if(b[p++]!==0)throw Error("range init");for(let k=0;k<4;k++)code=((code<<8)|b[p++])>>>0;
function norm(){if(range<0x1000000){range=(range<<8)>>>0;code=((code<<8)|b[p++])>>>0;}}
function bit(a,i){let v=a[i],bound=((range>>>11)*v)>>>0,ret;if(code<bound){range=bound;a[i]=v+((2048-v)>>>5);ret=0}else{range=(range-bound)>>>0;code=(code-bound)>>>0;a[i]=v-(v>>>5);ret=1}norm();return ret}
function tree(a,off,n){let m=1;for(let k=0;k<n;k++)m=(m<<1)|bit(a,off+m);return m-(1<<n)}
function rev(a,off,n){let m=1,v=0;for(let k=0;k<n;k++){let q=bit(a,off+m);m=(m<<1)|q;v|=q<<k}return v}
function direct(n){let v=0;for(let i=0;i<n;i++){range>>>=1;let q=0;if(code>=range){code=(code-range)>>>0;q=1}v=v*2+q;norm()}return v}
function len(L,ps){if(!bit(L[0],0))return tree(L[1],ps*8,3);if(!bit(L[0],1))return 8+tree(L[2],ps*8,3);return 16+tree(L[3],0,8)}
while(pos<target){let dpos=pos-dictStart,ps=dpos&((1<<pb)-1),idx=state*16+ps;
if(!bit(P.match,idx)){let prev=pos>dictStart?out[pos-1]:0,off=0x300*((dpos&((1<<lp)-1))<<lc|(prev>>(8-lc))),sym=1;
if(state>=7){if(reps[0]>=dpos)throw Error("literal distance");let mb=out[pos-reps[0]-1];do{let m=(mb>>7)&1;mb=(mb<<1)&255;let v=bit(P.literal,off+((1+m)<<8)+sym);sym=(sym<<1)|v;if(m!==v){while(sym<256)sym=(sym<<1)|bit(P.literal,off+sym);break}}while(sym<256)}
else while(sym<256)sym=(sym<<1)|bit(P.literal,off+sym);
out[pos++]=sym-256;state=state<4?0:state<10?state-3:state-6;
}else{
let l;if(bit(P.rep,state)){if(!bit(P.g0,state)){if(!bit(P.rep0long,idx)){state=state<7?9:11;l=1}else l=0}else{let d;if(!bit(P.g1,state))d=reps[1];else{if(!bit(P.g2,state))d=reps[2];else{d=reps[3];reps[3]=reps[2]}reps[2]=reps[1]}reps[1]=reps[0];reps[0]=d;l=0}
if(l!==1){l=len(P.rlen,ps)+2;state=state<7?8:11}
}else{reps[3]=reps[2];reps[2]=reps[1];reps[1]=reps[0];l=len(P.len,ps)+2;state=state<7?7:10;let slot=tree(P.slot,Math.min(l-2,3)*64,6);if(slot<4)reps[0]=slot;else{let nd=(slot>>1)-1,base=(2|(slot&1))*2**nd;if(slot<14)reps[0]=base+rev(P.dist,base-slot-1,nd);else reps[0]=base+direct(nd-4)*16+rev(P.align,0,4)}}
if(reps[0]>=dpos||pos+l>target)throw Error("bad match "+JSON.stringify({pos,l,d:reps[0],dpos,p,end,target}));while(l--){out[pos]=out[pos-reps[0]-1];pos++}
}
}
if(p>end)throw Error("range overrun");p=end;
}
let lines="",res=[];for(let i=0;i<pos;i+=32768)lines+=String.fromCharCode(...out.subarray(i,Math.min(pos,i+32768)));let all=lines.trim().split(/\r?\n/);return {header:all[0],count:all.length-1,sodium:all.filter(x=>x.startsWith("SODIUM-")),decodedBytes:pos,raw:out.subarray(0,pos)};
}
