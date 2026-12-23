"use strict";
// For n=6, r+s<=18.
function BGG(lam){
 const m=lam.length,N=m*(m-1)/2,P=10007;
 // Construct the Bruhat graph, then choose signs around each diamond.
 const perm=[],levels=Array.from({length:N+1},()=>[]),edges=[];
 function gen(w,mask,j){
   if(w.length===m){
     const y=w.map(i=>lam[i]-i);
     const u={y,beta:y.map((v,i)=>-i-v),j,id:perm.length,edges:[]};
     perm.push(u);levels[j].push(u);return;
   }
   let count=0;
   for(let x=0;x<m;x++)if(!(mask&(1<<x))){
     gen([...w,x],mask|(1<<x),j+count);count++;
   }
 }
 gen([],0,0);
 for(const u of perm)for(const v of levels[u.j+1]||[]){
   const diff=u.y.map((x,i)=>x!==v.y[i]?i:-1).filter(i=>i>=0);
   if(diff.length!==2)continue;
   const [a,b]=diff,e={a,b,d:u.y[a]-u.y[b],id:edges.length,u,v};
   edges.push(e);u.edges.push(e);
 }
 // Solve for edge signs over F_2, one equation per diamond.
 const lin=new Map();
 for(const u of perm){
   const first=new Map();
   for(const e of u.edges)for(const f of e.v.edges){
     const old=first.get(f.v.id);
     if(!old){first.set(f.v.id,[e.id,f.id]);continue;}
     let eq=new Set([...old,e.id,f.id]),val=1;
     while(eq.size){
       const i=Math.max(...eq);
       if(!lin.has(i)){lin.set(i,[eq,val]);break;}
       const [s,t]=lin.get(i);val^=t;
       for(const j of s)if(eq.has(j))eq.delete(j);else eq.add(j);
     }
     if(!eq.size&&val)throw Error("signs");
   }
 }
 for(const e of edges){
   let [s,t]=lin.get(e.id)||[[],0];
   for(const i of s)if(i!==e.id)t^=edges[i].bit;
   e.bit=t;e.sign=t?-1:1;
 }
 const roots=[],ix=Array.from({length:m},()=>[]);
 for(let j=0;j<m;j++)for(let i=j+1;i<m;i++){
   ix[i][j]=roots.length;roots.push([i,j]);
 }
 // Intern the base-11 even part and reserve 30 bits for the odd masks.
 const base=2**30, pow=roots.map((_,i)=>11**i);
 let codes=[],codemap=new Map();
 function pack(odd,sym){
   let z=codemap.get(sym);
   if(z===undefined){z=codes.length;codes.push(sym);codemap.set(sym,z);}
   if(z>=2**23)throw Error("packed key");
   return z*base+odd;
 }
 function parity(x){x^=x>>>16;x^=x>>>8;x^=x>>>4;return (0x6996>>>(x&15))&1;}
 // Enumerate basis monomials with the prescribed weight and bidegree.
 function basis(u,r,s){
   const vv=u.beta.slice(),out=[];
   function rec(t,key,sym,a,b){
     if(a<0||b<0)return;
     if(t===N){if(!a&&!b&&!vv[m-1])out.push(pack(key,sym));return;}
     const [i,j]=roots[t],q=vv[j];
     if(q<0||q>a+b)return;
     let net=0,tot=Math.max(q,2*q-2*(m-i)),neg=0;
     for(let h=j+1;h<m;h++){
       const v=vv[h];net+=v;
       if(net+(h>=i?q:0)<0)return;
       if(v>0)tot+=Math.max(v,2*v-2*(m-h-1));
       else neg+=Math.max(-v,-2*v-2*(h-j-1+(h>=i)));
       if(tot>a+b||neg>a+b)return;
     }
     for(let h=i===m-1?q:0;h<=q;h++){
       vv[j]-=h;vv[i]+=h;
       if(!h)rec(t+1,key,sym,a,b);
       else{
         rec(t+1,key,sym+h*pow[t],a-h,b-h);
         rec(t+1,key+2**t,sym+(h-1)*pow[t],a-h,b-h+1);
         rec(t+1,key+2**(t+N),sym+(h-1)*pow[t],a-h+1,b-h);
         if(h>=2)rec(t+1,key+2**t+2**(t+N),sym+(h-2)*pow[t],a-h+1,b-h+1);
       }
       vv[j]+=h;vv[i]-=h;
     }
   }
   rec(0,0,0,r,s);return out;
 }
 // Simple-root actions on the two exterior factors and the even variables.
 const ops=Array.from({length:m-1},(_,a)=>{
   const out=[],simple=ix[a+1][a];
   for(let t=0;t<N;t++){
     const [i,j]=roots[t];
     if(i===a||j===a+1){
       const k=i===a?ix[a+1][j]:ix[i][a],sg=i===a?-1:1;
       for(const h of [0,N]){
         const p=2**(t+h),q=2**(k+h);
         out.push([0,p,q,q-p,Math.abs(q-p)-Math.min(p,q),sg]);
       }
       out.push([1,pow[t],pow[k]-pow[t],sg]);
     }
     if(j===a||j===a+1){
       const sg=j===a?1:-1;
       for(const [p,q,f] of [[2**t,2**(N+simple),sg],[2**(N+t),2**simple,-sg]])
         out.push([2,pow[t],p+q,p+q,(p-1)^(q-1),p<q?f:-f]);
     }
   }
   return out;
 });
 function add(v,x,c){
   if(!c)return;
   const f=((v.get(x)||0)+c)%P;
   if(f)v.set(x,f);else v.delete(x);
 }
 function step(v,a,count=1){
   for(let r=0;r<count&&v.size;r++){
     const out=new Map();
     for(const [x,c] of v){
       const sym=codes[Math.floor(x/base)],odd=x%base;
       for(const op of ops[a]){
         if(!op[0]){
           if((odd&op[1])&&!(odd&op[2]))add(out,x+op[3],c*op[5]*(parity(odd&op[4])?-1:1));
           continue;
         }
         const h=Math.floor(sym/op[1])%11;
         if(!h)continue;
         if(op[0]===1)add(out,pack(odd,sym+op[2]),c*h*op[3]);
         else if(!(odd&op[2]))add(out,pack(odd+op[3],sym-op[1]),c*h*op[5]*(parity(odd&op[4])?-1:1));
       }
     }
     v=out;
   }
   return v;
 }
 // Apply a BGG cover operator to a sparse column.
 function apply(e,v){
   function one(v,a,x){
     if(!v.size)return v;
     if(a===e.b-1)return step(v,a);
     const q=x-e.u.y[a+1],out=new Map();
     if(q)for(const [h,z] of one(step(v,a),a+1,x))add(out,h,q*z);
     if(q!==1)for(const [h,z] of step(one(v,a+1,x),a))add(out,h,(1-q)*z);
     return out;
   }
   for(let i=0;i<e.d&&v.size;i++)v=one(v,e.a,e.u.y[e.a]-i);
   return v;
 }
 function inv(a){
   let b=1,x=P-2;
   while(x){if(x&1)b=b*a%P;a=a*a%P;x>>=1;}
   return b;
 }
 return function check(r,s,k){
   const j=r+s-k;
   codes=[];codemap.clear();
   // The support exclusions in 01-support.js give exactness above j.
   // The alternating tail dimension is therefore the required incoming rank.
   let count=0,rank=0,total=0,goal=0;
   for(let h=j;h<=N;h++)for(const w of levels[h]){
     const keys=basis(w,r,s);
     goal+=((h-j)%2?-1:1)*keys.length;
     if(h===j){
       w.rows=new Map();
       for(const x of keys)w.rows.set(x,count++);
     }
   }
   if(goal<0||goal>count)throw Error("invalid rank target "+[r,s,count,goal]);
   if(!count||!goal)return [r,s,count,goal,0];
   const piv=Array(count),active=levels[j-1].slice();
   for(const u of active){
     u.live=u.edges.filter(e=>e.v.rows.size);
     u.score=u.live.reduce((a,e)=>a+(e.b-e.a)**2*e.d,0);
   }
   active.sort((a,b)=>a.score-b.score);
   // Stream columns modulo P, using one bit per active row.
   const vals=new Float64Array(count+64),hit=new Uint32Array((count+31)>>5);
   for(const w of active){
     if(!w.live.length)continue;
     for(const x of basis(w,r,s)){
       total++;
       let lo=hit.length,hi=-1;
       for(const e of w.live)for(const [y,c] of apply(e,new Map([[x,e.sign]]))){
         const row=e.v.rows.get(y);
         if(row===undefined)throw Error("weight");
         let p=count-1-row,b=p>>5;
         vals[p]+=c;hit[b]|=1<<(p&31);
         if(lo>b)lo=b;if(hi<b)hi=b;
       }
       let lead=-1,xs=[],ys=[],u=0;
       for(let h=lo;h<=hi;h++)while(hit[h]){
         const i=(h<<5)+31-Math.clz32(hit[h]&-hit[h]);
         hit[h]&=hit[h]-1;
         const z=vals[i]%P;vals[i]=0;
         if(!z)continue;
         if(lead<0){
           const old=piv[i];
           if(old){
             const q=old[0],v=old[1];
             for(let g=0;g<q.length;g++){
               const p=q[g],b=p>>>5;
               vals[p]-=z*v[g];hit[b]|=1<<(p&31);
               if(hi<b)hi=b;
             }
             continue;
           }
           lead=i;u=inv(z);
         }else{xs.push(i);ys.push(z*u%P);}
       }
       if(lead>=0){
         piv[lead]=[new Int32Array(xs),new Int32Array(ys)];
         if(++rank===goal)return [r,s,count,goal,total];
       }
     }
   }
   throw Error("unresolved "+[r,s,count,goal,rank]);
 };
}

// A and B have r+s <= 18, with r <= s by symmetry.
for(const [w,min] of [[[3,3,-1,-1,-2,-2],6],[[3,3,0,-2,-2,-2],7]]){
 const f=BGG(w),rows=[];
 for(let T=2*min;T<=18;T++)for(let r=min;2*r<=T;r++){
   const z=f(r,T-r,5);
   if(z[2])rows.push(z);
   console.log(JSON.stringify([w,z]));
 }
 if(rows.length!==(min===6?14:9))throw Error("number of cases");
}
