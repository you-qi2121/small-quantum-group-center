"use strict";
// This encoding is for n=5, r+s<=14 only.
function BGG(lam,k){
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
 const pow=roots.map((_,i)=>2**(2*N)*8**i);
 const div=(x,d)=>Math.floor(x/d)%8;
 function parity(x){x^=x>>>16;x^=x>>>8;x^=x>>>4;return (0x6996>>>(x&15))&1;}
 // Enumerate basis monomials with the prescribed weight and bidegree.
 function basis(u,r,s){
   const vv=u.beta.slice(),out=[];
   function rec(t,key,a,b){
     if(a<0||b<0)return;
     if(t===N){if(!a&&!b&&!vv[m-1])out.push(key);return;}
     const [i,j]=roots[t],q=vv[j];
     if(q<0||q>a+b)return;
     for(let h=i===m-1?q:0;h<=q;h++){
       vv[j]-=h;vv[i]+=h;
       if(!h)rec(t+1,key,a,b);
       else{
         rec(t+1,key+h*pow[t],a-h,b-h);
         rec(t+1,key+(h-1)*pow[t]+2**t,a-h,b-h+1);
         rec(t+1,key+(h-1)*pow[t]+2**(t+N),a-h+1,b-h);
         if(h>=2)rec(t+1,key+(h-2)*pow[t]+2**t+2**(t+N),a-h+1,b-h+1);
       }
       vv[j]+=h;vv[i]-=h;
     }
   }
   rec(0,0,r,s);return out;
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
         out.push([2,pow[t],p+q,p+q-pow[t],(p-1)^(q-1),p<q?f:-f]);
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
     for(const [x,c] of v)for(const op of ops[a]){
       if(op[0]===1){const h=div(x,op[1]);if(h)add(out,x+op[2],c*h*op[3]);continue;}
       if(x&op[2])continue;
       const h=op[0]?div(x,op[1]):((x&op[1])?1:0);
       if(h)add(out,x+op[3],c*h*op[5]*(parity(x&op[4])?-1:1));
     }
     v=out;
   }
   return v;
 }
 function bin(x,r){let v=1;for(let h=0;h<r;h++)v=v*(x-h)/(h+1);return v;}
 // Apply a BGG cover operator to a sparse column.
 function apply(e,v,a=e.a){
   if(!v.size)return v;
   if(a===e.b-1)return step(v,a,e.d);
   const q=e.u.y[e.a]-e.u.y[a+1],out=new Map();
   for(let t=e.d;t>=0;t--){
     const z=bin(e.d-q,t)*bin(q,e.d-t);
     if(z)for(const [x,c] of step(apply(e,v,a+1),a,t))add(out,x,z*c);
     if(t)v=step(v,a);
   }
   return out;
 }
 function inv(a){
   let b=1,x=P-2;
   while(x){if(x&1)b=b*a%P;a=a*a%P;x>>=1;}
   return b;
 }
 return function calc(r,s){
   const j=r+s-k;
   for(const w of perm){
     w.rows=new Map();w.keys=Math.abs(w.j-j)<=1?basis(w,r,s):[];
   }
   const dims=[j-1,j,j+1].map(t=>{
     let h=0;
     for(const w of levels[t]||[])for(const x of w.keys)w.rows.set(x,h++);
     return h;
   });
   if(!dims[1])return null;
   function rank(t){
     const piv=new Map(),cols=[];
     for(const w of levels[t]||[])for(const x of w.keys){
       const v=new Map();
       for(const e of w.edges)if(e.v.keys.length){
         for(const [y,c] of apply(e,new Map([[x,e.sign]]))){
           const row=e.v.rows.get(y);
           if(row===undefined)throw Error("weight");
           add(v,row,c);
         }
       }
       cols.push(new Map(v));
       while(v.size){
         const row=Math.min(...v.keys()),z=v.get(row),old=piv.get(row);
         if(!old){
           const l=inv(z);for(const [a,b] of v)v.set(a,b*l%P);
           piv.set(row,v);break;
         }
         for(const [a,b] of old)add(v,a,-z*b);
       }
     }
     return [piv.size,cols];
   }
   const [a,col]=rank(j-1),[b,col2]=rank(j);
   for(const v of col){
     const h=new Map();
     for(const [row,c] of v)for(const [i,d] of col2[row])add(h,i,c*d);
     if(h.size)throw Error("composition");
   }
   if(a+b!==dims[1])throw Error("rank");
   return [r,s,...dims,a,b];
 };
}

// Each row gives the weight, k, minimum r+s and expected nonempty count.
for(const [label,k,lo,expected] of [
 [[2,2,0,-2,-2],3,3,10],[[2,1,1,-2,-2],3,3,12],
 [[2,2,0,-1,-3],4,4,15],[[2,1,0,0,-3],3,3,12],
 [[1,1,1,-1,-2],2,11,7]]){
 const f=BGG(label,k),checks=[];
 for(let T=lo;T<=10+k;T++)for(let r=0;2*r<=T;r++){
   const z=f(r,T-r);if(z)checks.push(z);
 }
 if(checks.length!==expected)throw Error("unexpected number of cases for "+label);
 console.log(JSON.stringify([label,checks]));
}
