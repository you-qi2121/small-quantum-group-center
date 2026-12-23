"use strict";
const sum=x=>x.reduce((a,b)=>a+b,0), neg=x=>x.slice().reverse().map(v=>-v);
// Bound the parent degree before generating the support by flag induction.
function bound(r,k){
  let t=0;
  while(t+1<r && 2*(t+1)**2+(t+1)<=r*(r-1)/2+k) t++;
  return k+t;
}
// Apply the Pieri and Borel-Weil-Bott tests in both dual orientations.
function next(table,K){
  let r=table[0][0].length, out=Array.from({length:K+1},()=>new Map());
  for (let s=0;s<table.length;s++) for (const nu of table[s]) {
    const u=[], B=r+K-s;
    function rec(j,d,c0,c1){
      if(j<r){
        const room=B-d-c0;
        let hi=Math.min(room,1+Math.floor(room/2));
        if(j)hi=Math.min(hi,u[j-1]-nu[j],nu[j-1]+2-nu[j]);
        for(let a=0;a<=hi;a++){
          u[j]=nu[j]+a;
          rec(j+1,d+a,c0+Math.max(0,a-2),j?c1+Math.min(u[j-1]-nu[j-1],u[j-1]-u[j]):0);
        }
        return;
      }
      let i=0;
      while(i<r && u[i]+d>i+1)i++;
      if(i<r && u[i]+d===i+1)return;
      const t=i-d, lo=Math.max(0,s-t+c0),hi=Math.min(K,s-t+c1+u[r-1]-nu[r-1]);
      if(lo>hi)return;
      const w=u.map((a,j)=>a-Number(j<i));
      w.splice(i,0,t);
      const key=w.join();
      for(let k=lo;k<=hi;k++)out[k].set(key,w);
    }
    rec(0,0,0,0);
  }
  return out.map((T,k)=>[...T.values()].filter(w=>T.has(neg(w).join())));
}
function flags(M){
  const K=[], F=[], log=[];
  K[M]=0;
  for(let r=M-1;r>=2;r--)K[r]=bound(r,K[r+1]);
  F[1]=[[[0]]];
  for(let n=2;n<=M;n++){
    const T=next(F[n-1],K[n]);
    // Five previously proved exclusions in degree two (Appendix B).
    // The earlier BGG matrices are inputs to the argument, not rebuilt here.
    const removed=[];
    if(n>=4&&n<=6) T[2]=T[2].filter(w=>{
      if (w[0]===2&&w[n-1]===-2&&w[1]<=1&&w[n-2]>=-1&&w.join()===neg(w).join()){
        removed.push(w);return false;
      }
      return true;
    });
    if(removed.length!==([0,0,0,0,1,1,3][n]||0))throw Error("prior exclusions at "+n);
    // A nonzero label in degree zero must have both extreme coordinates.
    const base=T[0].filter(w=>w[0]!==0);
    T[0]=T[0].filter(w=>w[0]===0||w[0]>=2&&w[n-1]<=-2);
    log.push([n,K[n],sum(T.map(x=>x.length)),removed,base.length,T[0].length]);
    F[n]=T;
  }
  return {F,log};
}

function* subsets(n,r,a=0,I=[]){
  if(!r){yield I;return;}
  for(let j=a;j<=n-r;j++) yield*subsets(n,r-1,j+1,I.concat(j));
}
function cut(A,B,v,lim){
  let z=0;
  for(let h=1;h<=Math.min(lim,A.length);h++){
    z+=A[h-1];
    if(z>v+sum(B.map(x=>Math.min(x,2*h))))return false;
  }
  return true;
}
// For each shuffle, check whether both margins can be realized.
// Passing these necessary inequalities does not assert occurrence.
function grass(F,w,k,r,lim=1,stats=null){
  const n=w.length,s=n-r;
  let pass=false;
  for(const I of subsets(n,r)){
    const L=[],R=[];
    let i=0, H=k;
    for(let j=0;j<n;j++){
      if(I[i]===j){L.push(w[j]-j+i);H+=w[j];i++;}
      else R.push(w[j]+r-i);
    }
    if(H<0)continue;
    if(H>=F[r].length||H>=F[s].length){
      throw Error("degree cap too small");
    }
    for(let d=0;d<=H;d++)for(const x of F[r][d]){
      if(x.some((q,j)=>q<L[j]))continue;
      const A=x.map((q,j)=>q-L[j]).sort((a,b)=>b-a);
      for(let e=0;e<=H-d;e++)for(const y of F[s][e]){
        if(y.some((q,j)=>q>R[j]))continue;
        const B=y.map((q,j)=>R[j]-q).sort((a,b)=>b-a);
        const v=H-d-e;
        if(v>sum(A))continue;
        const ok=cut(A,B,v,lim)&&cut(B,A,v,lim);
        if(stats)stats.push([I,d,e,v,A,B,ok,x,y]);
        if(ok){if(!stats)return true;pass=true;}
      }
    }
  }
  return pass;
}
function pieri(F,w,k){
  for(let i=0;i<w.length;i++){
    const t=w[i],d=i-t;
    if(d<0||k+t<0)continue;
    const u=w.slice(0,i).map(x=>x+1).concat(w.slice(i+1));
    for(let c=0;c<=Math.min(d,k+t);c++){
      let T=F[u.length][k+t-c];if(!T)continue; // see the proved parent cap
      outer:for(let nu of T){
        let lo=0,hi=0;
        for(let j=0;j<u.length;j++){
          const a=u[j]-nu[j];
          if(a<0||u[j+1]>nu[j]+2)continue outer;
          lo+=Math.max(a-2,0);hi+=Math.min(a,u[j]-(u[j+1]??-Infinity));
        }
        if(lo<=c&&c<=hi)return true;
      }
    }
  }
  return false;
}

function audit(F,log,print){
  function need(x){if(!x)throw Error("unexpected support");}
  print(log);
  need(log.slice(0,8).every(a=>a[5]===1));
  let ten=F[10][0].filter(w=>w[0]);
  need(ten.length===11);
  let margins=ten.map(w=>{
    let a=[];
    need(!grass(F,w,0,3,1,a));
    return a.length;
  });
  print(["Gr3 at 10",margins.sort((a,b)=>b-a)]);
  need(margins.join()==="6,4,3,3,0,0,0,0,0,0,0");
  F[10][0]=[Array(10).fill(0)];
  let T=F[11][0].filter(w=>w[0]&&[w,neg(w)].every(u=>pieri(F,u,0)));
  const counts=[T.length];
  for(let r=2;r<=5;r++){
    T=T.filter(w=>[w,neg(w)].every(u=>grass(F,u,0,r,100)));
    counts.push(T.length);
  }
  print(["11",counts,T]);
  need(counts.join()==="61,45,23,5,1"&&T[0].join()==="2,2,2,0,0,0,0,0,-2,-2,-2");
  F[1]=[[[0]],[],[],[],[],[],[],[]];
  function right(z,k,r){
    const a=[];grass(F,z,k,r,100,a);
    const rows=a.filter(x=>x[6]);
    need(rows.every(x=>x[1]===0&&x[3]===0));
    const d=new Map(rows.map(x=>[x[2]+"."+x[8],[x[2],x[8]]]));
    print([z,k,r,rows.length,[...d.keys()]]);
    return [...d.values()];
  }
  right(T[0],0,1);
  const six=new Map();
  const children=right(T[0],0,3);
  need(children.map(([k,y])=>neg(y).join()).sort().join("|")===
       "2,2,2,-1,-1,-1,-1,-2|2,2,2,0,-1,-1,-2,-2|2,2,2,0,0,-2,-2,-2");
  for(const [k,y] of children){
    need(k===2);
    for(const [e,z] of right(neg(y),k,2))six.set(e+"."+z,[e,z]);
  }
  need(six.size===4);
  for(const [e,z] of six.values()){
    if(e===2){
      need(z.join()==="2,2,-1,-1,-1,-1");
      for(const [f,u] of right(neg(z),e,1))
        need(f===3&&["2,1,1,-2,-2","2,2,0,-2,-2"].includes(u.join()));
    }else need(e===3&&["2,2,1,-1,-2,-2","2,2,0,0,-2,-2","2,2,0,-1,-1,-2"].includes(z.join()));
  }
}
const {F,log}=flags(11);
audit(F,log,x=>console.log(JSON.stringify(x)));
function parents(F,w,k){
 const list=[];
 for(let i=0;i<w.length;i++){
   const t=w[i],d=i-t;
   if(d<0||k+t<0)continue;
   const u=w.slice(0,i).map(x=>x+1).concat(w.slice(i+1));
   for(let c=0;c<=Math.min(d,k+t);c++){
     const T=F[u.length][k+t-c];if(!T)throw Error("parent cap");
     outer:for(const nu of T){
       let lo=0,hi=0;
       for(let j=0;j<u.length;j++){
         const a=u[j]-nu[j];
         if(a<0||u[j+1]>nu[j]+2)continue outer;
         lo+=Math.max(a-2,0);hi+=Math.min(a,u[j]-(u[j+1]??-Infinity));
       }
       if(lo<=c&&c<=hi)list.push([k+t-c,nu.join(),d,c,i]);
     }
   }
 }
 return list;
}
// Follow the projective parents of the three dual size-eight weights.
// In the final rows d+c is the shift in total bidegree.
function alternative(F){
 const A=[3,3,-1,-1,-2,-2],B=[3,3,0,-2,-2,-2],C=[3,3,-1,-1,-1,-3];
 for(const w of [A,B,C])
   for(let k=0;k<5;k++)if(F[6][k].some(x=>x.join()===w.join()))
     throw Error("early term in tail");
 // Each row lists k, the child and the complete set of [degree, parent] pairs.
 // Reverse the first two size-seven flags before the next projection.
 const u=[2,1,1,1,1,-3,-3], v=[2,2,1,1,0,-3,-3], w=[3,3,0,0,-2,-2,-2];
 const z=[1,1,1,1,-2,-2];
 const first=[2,2,0,-2,-2], second=[2,1,1,-2,-2];
 const common=[[3,first],[3,neg(second)],[2,[2,1,-1,-1,-1]]];
 const cases=[
   [2,[2,2,2,-1,-1,-1,-1,-2],[[4,neg(u)]]],
   [2,[2,2,2,0,-1,-1,-2,-2],[[4,neg(v)]]],
   [2,[2,2,2,0,0,-2,-2,-2],[[4,w]]],
   [4,u,[[5,neg(A)],[5,neg(B)],[5,neg(C)]]],
   [4,v,[[5,neg(B)]]],
   [4,w,[[2,neg(z)]]],
   [2,z,[[3,first],[3,second]]],
   [5,A,[...common,[4,first]]],
   [5,B,common],
   [5,C,[[4,[2,2,0,-1,-3]],[3,[2,1,0,0,-3]]]]
 ];
 for(const [k,child,want] of cases){
   const rows=parents(F,child,k);
   const actual=new Set(rows.map(([e,y])=>e+"."+y));
   if(actual.size!==want.length||want.some(([e,y])=>!actual.has(e+"."+y)))
     throw Error("unexpected parents for "+child);
   if(child===A||child===B)for(const [e,y,d,c] of rows){
     if((e===2&&(d!==7||c!==1))||(e===4&&d+c!==4))
       throw Error("unexpected bidegree shift for "+child);
   }
   console.log(JSON.stringify([k,child,rows]));
 }
}
alternative(F);
