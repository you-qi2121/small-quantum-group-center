// Integral sparse BGG action, C4 through column eight.
// Compile with /checked+ /optimize+. Only bit-mask and hash arithmetic wraps.
using System;
using System.IO;
using System.Diagnostics;
using System.Collections.Generic;
class BGG {
    struct Term : IEquatable<Term> {
        public readonly uint low;
        public readonly ulong high;
        public Term(uint x, ulong y) { low=x; high=y; }
        public Term(BinaryReader b) { low=b.ReadUInt32(); high=b.ReadUInt64(); }
        public Term Next(uint x, ulong y) {
            return new Term(unchecked(low+x),unchecked(high+y));
        }
        public bool Equals(Term t) { return low==t.low && high==t.high; }
        public override bool Equals(object x) { return x is Term && Equals((Term)x); }
        public override int GetHashCode() {
            ulong h=unchecked((high^(high>>31)^((ulong)low*0x85ebca6bUL))*0x9e3779b97f4a7c15UL);
            return unchecked((int)(h^(h>>32)));
        }
    }
    // Reusable sparse vectors. Indices are packed monomials, never coefficients.
    class Vec {
        public int count;
        public Term[] keys;
        public long[] vals;
        int[] ptr, used;
        public Vec() { Init(64); }
        void Init(int m) {
            keys=new Term[m]; vals=new long[m];
            ptr=new int[2*m]; used=new int[m]; count=0;
        }
        public void Clear() {
            for(int j=0;j<count;++j) ptr[used[j]]=0;
            count=0;
        }
        void Grow() {
            Term[] k=keys; long[] v=vals; int n=count;
            Init(n*2);
            for(int j=0;j<n;++j) if(v[j]!=0) Add(k[j],v[j]);
        }
        public void Add(Term k,long c) {
            if(c==0) return;
            int m=ptr.Length-1;
            int i=k.GetHashCode()&m;
            while(ptr[i]!=0) {
                int j=ptr[i]-1;
                if(keys[j].Equals(k)){vals[j]+=c;return;}
                i=(i+1)&m;
            }
            if(count==keys.Length) { Grow(); Add(k,c);return; }
            keys[count]=k; vals[count]=c; used[count]=i;
            ptr[i]=++count;
        }
        public void Add(Vec v,long c) {
            for(int j=0;j<v.count;++j) Add(v.keys[j],v.vals[j]*c);
        }
    }
    struct Exterior {
        public uint mask,on,parity,change;
        public ulong delta;
        public long coeff;
    }
    struct Symmetric {
        public int shift;
        public ulong delta;
        public long coeff;
    }
    class Rule {
        Exterior[] ext;
        Symmetric[] sym;
        public Rule(BinaryReader b) {
            ext=new Exterior[b.ReadInt32()];
            for(int j=0;j<ext.Length;++j) {
                ext[j].mask=b.ReadUInt32(); ext[j].on=b.ReadUInt32();
                ext[j].parity=b.ReadUInt32(); ext[j].change=b.ReadUInt32(); ext[j].delta=b.ReadUInt64();
                ext[j].coeff=b.ReadInt64();
            }
            sym=new Symmetric[b.ReadInt32()];
            for(int j=0;j<sym.Length;++j) {
                sym[j].shift=b.ReadInt32(); sym[j].delta=b.ReadUInt64();
                sym[j].coeff=b.ReadInt64();
            }
        }
        public void Apply(Vec v,Vec w,long a) {
            for(int j=0;j<v.count;++j) {
                long c=v.vals[j]*a;
                if(c==0) continue;
                Term t=v.keys[j]; uint low=t.low;
                for(int i=0;i<ext.Length;++i) {
                    if((low & ext[i].mask)!=ext[i].on)continue;
                    uint x=low&ext[i].parity;
                    x^=x>>16; x^=x>>8; x^=x>>4;
                    long y=c*ext[i].coeff;
                    if(((0x6996>>(int)(x&15))&1)!=0)y=-y;
                    w.Add(t.Next(ext[i].change,ext[i].delta),y);
                }
                for(int i=0;i<sym.Length;++i) {
                    long n=(long)((t.high>>sym[i].shift)&15);
                    if(n>0) w.Add(t.Next(0,sym[i].delta),n*c*sym[i].coeff);
                }
            }
        }
    }
    static Rule[] roots = new Rule[32];
    static Vec[] pool = new Vec[96];
    class Node {
        int side;
        long coeff;
        Rule[] steps;
        Node[] kids;
        public Node(BinaryReader b) {
            side=b.ReadInt32();coeff=b.ReadInt64();
            steps=new Rule[b.ReadInt32()];
            if(side!=-1)kids=new Node[steps.Length];
            for(int j=0;j<steps.Length;++j) {
                steps[j]=roots[b.ReadInt32()];
                if(side!=-1)kids[j]=new Node(b);
            }
        }
        public void Eval(Vec v,Vec w,int dep) {
            if(v.count==0)return;
            if(side==-1) {
                if(steps.Length==0) {w.Add(v,coeff); return;}
                for(int j=0;j<steps.Length-1;++j) {
                    Vec b=pool[dep+(j&1)];
                    b.Clear();steps[j].Apply(v,b,1);
                    if(b.count==0)return;
                    v=b;
                }
                steps[steps.Length-1].Apply(v,w,coeff);
                return;
            }
            Vec mid=pool[dep];
            for(int j=0;j<steps.Length;++j) {
                mid.Clear();
                if(side==0) {kids[j].Eval(v,mid,dep+1);steps[j].Apply(mid,w,1);}
                else {steps[j].Apply(v,mid,1);kids[j].Eval(mid,w,dep+1);}
            }
        }
    }
    class Edge {
        Dictionary<Term,int> table;
        long sign;
        Node op;
        public Edge(BinaryReader b,Dictionary<Term,int>[] idx){
            table=idx[b.ReadInt32()]; sign=b.ReadInt64();
            op=new Node(b);
        }
        public void Apply(Vec t,Vec w,BinaryWriter outp){
            w.Clear();
            op.Eval(t,w,0);
            for(int i=0;i<w.count;++i) {
                long c=w.vals[i];
                if(c==0)continue;
                outp.Write(table[w.keys[i]]);
                outp.Write(c*sign);
            }
        }
    }
    public static void Main(string[] args){
        if(args.Length==3){ModRank.Verify(args);return;}
        if(args.Length!=1)throw new ArgumentException("Expected a matrix input or a rank input with two grade orders.");
        for(int i=0;i<pool.Length;++i)pool[i]=new Vec();
        using(var b=new BinaryReader(new BufferedStream(File.OpenRead(args[0]),1<<18)))
        using(var o=new BinaryWriter(new BufferedStream(Console.OpenStandardOutput(),1<<18))){
            for(int i=16;i<32;++i) roots[i]=new Rule(b);
            int n=b.ReadInt32();
            var idx=new Dictionary<Term,int>[n];int k=0;
            for(int i=0;i<n;++i){
                int size=b.ReadInt32();
                var table=new Dictionary<Term,int>(size);
                for(int j=0;j<size;++j)table.Add(new Term(b),k++);
                idx[i]=table;
            }
            int blocks=b.ReadInt32();
            Vec src=new Vec(),dst=new Vec();
            var buf=new MemoryStream(); var row=new BinaryWriter(buf);
            for(int i=0;i<blocks;++i) {
                var edges=new Edge[b.ReadInt32()];
                for(int j=0;j<edges.Length;++j)edges[j]=new Edge(b,idx);
                int size=b.ReadInt32();
                for(int j=0;j<size;++j) {
                    src.Clear();src.Add(new Term(b),1);
                    buf.Position=0;
                    foreach(var edge in edges)edge.Apply(src,dst,row);
                    int len=(int)buf.Position;
                    o.Write(len);
                    o.Write(buf.GetBuffer(),0,len);
                }
            }
            if(b.BaseStream.ReadByte()!=-1)throw new Exception("extra bytes");
        }
    }
}

// Both matrices are given by columns. Row reduction of the transposed
// incoming matrix selects coordinates to discard in the middle term.
// A full column rank on the remaining outgoing columns suffices for
// vanishing. See data/verification/c4/midpoints.md for the argument.
class ModRank{
 const int P=65521;
 static int[] inv=new int[P];
 static Stopwatch clock=Stopwatch.StartNew();
 static void log(params object[] a){Console.WriteLine(clock.Elapsed.TotalSeconds.ToString("0.0")+" "+string.Join(" ",a));}
 struct Pair{public int k,x;public Pair(int a,int b){k=a;x=b;}}
 class Sparse{
  int n; long[] z; int[] loc; int[] seen; int id; int[] order;
  uint[] pending; Pair[][] pivot; public int rank; public long steps;public long fill;
  List<int> keys=new List<int>();
  // Shorten normalized pivot rows by substituting later pivots. Keep
  // the old row if substitution would increase its length.
  public void refresh(bool complete=false){
   if(complete)keys.Sort();
   for(int ii=keys.Count-1;ii>=0;ii--){
    int k=keys[ii];var p=pivot[k];if(p.Length==0)continue;
    int j=0;while(j<p.Length && pivot[p[j].k]==null)j++;
    if(j==p.Length)continue;
    int effort=0;
    for(int h=0;h<p.Length;h++){var z0=pivot[p[h].k];effort+=z0==null?1:z0.Length;if(effort>Math.Max(100,3*p.Length))break;}
    if(!complete && effort>Math.Max(100,3*p.Length))continue;
    id++;int m=0;
    for(j=0;j<p.Length;j++){
     int w=p[j].k,v=p[j].x;
     var q=pivot[w];
     if(q==null){
      if(seen[w]!=id){seen[w]=id;loc[m++]=w;z[w]=0;}
      z[w]+=v;
     }else for(int t=0;t<q.Length;t++){
      int u=q[t].k;
      if(seen[u]!=id){seen[u]=id;loc[m++]=u;z[u]=0;}
      z[u]-=(long)q[t].x*v;
     }
    }
    int n0=0;
    for(j=0;j<m;j++){int w=loc[j];if(z[w]%P!=0)loc[n0++]=w;}
    if(!complete && n0>p.Length)continue;fill+=n0-p.Length;
    if(fill>36000000)throw new Exception("fill limit");
    Pair[] t0=new Pair[n0];for(j=0;j<n0;j++)t0[j]=new Pair(loc[j],(int)(z[loc[j]]%P));pivot[k]=t0;
   }
  }
  static int[] lookup=new int[65536];
  static Sparse(){ for(int i=1;i<65536;i++)lookup[i]=(i%2==1)?0:lookup[i>>1]+1;}
  public Sparse(int[] ord){n=ord.Length;z=new long[n];loc=new int[n];seen=new int[n];order=ord;pending=new uint[(n+31)>>5];pivot=new Pair[n][];}
  public bool used(int i){return pivot[order[i]]!=null;}
  // Reduce in increasing order of column priority. A false result only
  // postpones an expensive row. It never contributes to the rank.
  public bool insert(Pair[] row, int cap){long start=steps;
   int m=0,lo=pending.Length,hi=-1;
   id++;
   for(int j=0;j<row.Length;j++){
    int k=order[row[j].k]; if(seen[k]==id)throw new Exception("duplicate");
    seen[k]=id;loc[m++]=k;z[k]=row[j].x;
    int a=k>>5; if(a<lo)lo=a;if(a>hi)hi=a;pending[a]|=1u<<(k&31);
   }
   while(lo<=hi){
    uint bits=pending[lo];if(bits==0){lo++;continue;}
    int col=(lo<<5)+((bits&65535)!=0?lookup[bits&65535]:16+lookup[bits>>16]);
    pending[lo]=bits&(bits-1);int u=(int)(z[col]%P);if(u==0)continue;
    Pair[] p=pivot[col];
    if(p==null){
     int a=inv[u<0?u+P:u],l=0;
     for(int j=0;j<m;j++){int w=loc[j];if(w>col && z[w]%P!=0)loc[l++]=w;}
     var q=new Pair[l];
     for(int j=0;j<l;j++){int w=loc[j];q[j]=new Pair(w,(int)((z[w]%P)*a%P));}
     Array.Clear(pending,lo,hi-lo+1);pivot[col]=q;keys.Add(col);rank++;fill+=l;
     if(fill>34000000)throw new Exception("fill limit");
     return true;
    }
    if(steps-start>=cap){Array.Clear(pending,lo,hi-lo+1);return false;}
    steps++;
    for(int j=0;j<p.Length;j++){
     int w=p[j].k;if(seen[w]!=id){seen[w]=id;loc[m++]=w;z[w]=0;int a=w>>5;if(a>hi)hi=a;pending[a]|=1u<<(w&31);}
     z[w]-=(long)u*p[j].x;
    }
   }return true;
  }
 }
 static int[] Order(int[] g,int[] degree,int mode){
  int n=g.Length;var ord=new int[n];for(int i=0;i<n;i++)ord[i]=i;
  Array.Sort(ord,(a,b)=>{int c=(mode/10)*(g[a]-g[b]);if(c==0)c=((mode%10)==0?0:((mode%10)>0?1:-1))*(degree[a]-degree[b]);return c==0?a-b:c;});
  var r=new int[n];for(int i=0;i<n;i++)r[ord[i]]=i;return r;
 }
 static int Coef(BinaryReader b){return (int)(b.ReadInt64()%P);}
 public static void Verify(string[] args){
  inv[1]=1;for(int i=2;i<P;i++)inv[i]=P-(int)((long)(P/i)*inv[P%i]%P);
  int modeA=int.Parse(args[1]),modeB=int.Parse(args[2]);
  using(var fs=File.OpenRead(args[0]))using(var b=new BinaryReader(new BufferedStream(fs,1<<19))){
   int l=b.ReadInt32(),n=b.ReadInt32(),r=b.ReadInt32(),left=b.ReadInt32();
   log(l,n,r,left,n-left);var g=new int[n];for(int i=0;i<n;i++)g[i]=b.ReadInt32();
   var aa=new Pair[l][];for(int i=0;i<l;i++){int len=b.ReadInt32();if(len%12!=0)throw new InvalidDataException();int k=len/12;aa[i]=new Pair[k];for(int j=0;j<k;j++)aa[i][j]=new Pair(b.ReadInt32(),Coef(b));}
   int[] deg=new int[n],sizes=new int[r];
   var bc=new Pair[n][];
   for(int i=0;i<n;i++){int len=b.ReadInt32();if(len%12!=0)throw new InvalidDataException();int m=len/12;bc[i]=new Pair[m];for(int j=0;j<m;j++){
     int k=b.ReadInt32(),x=Coef(b);bc[i][j]=new Pair(k,x);if(x!=0){sizes[k]++;deg[i]++;}
   }}
   if(b.BaseStream.ReadByte()!=-1)throw new Exception("extra");
   // The grade controls pivot priority only. No off-diagonal term is dropped.
   var A=new Sparse(Order(g,deg,modeA));
   Array.Sort(aa,(x,y)=>x.Length-y.Length);
   foreach(var v in aa)if(!A.insert(v,100000000))throw new Exception("incoming reduction budget");
   log("A",A.rank,A.steps,A.fill);
   if(A.rank!=left)throw new Exception("inc");
   for(int i=0;i<n;i++)if(A.used(i))foreach(var v in bc[i])if(v.x!=0)sizes[v.k]--;
   var rows=new Pair[r][];
   for(int j=0;j<r;j++)rows[j]=new Pair[sizes[j]];
   for(int i=0;i<n;i++){if(!A.used(i))foreach(var v in bc[i])if(v.x!=0)rows[v.k][--sizes[v.k]]=new Pair(i,v.x);bc[i]=null;}
   A=null;bc=null;aa=null;GC.Collect();
   var B=new Sparse(Order(g,deg,modeB));
   Array.Sort(rows,(x,y)=>x.Length-y.Length);
   log("begin");
   int last=0; bool reduced=false;foreach(int cap in new int[]{25,200,2000,1000000}){int leftrows=0;for(int j=0;j<r&&B.rank<n-left;j++){
    if(rows[j]==null)continue;
    if(rows[j].Length==0||B.insert(rows[j],cap))rows[j]=null;else leftrows++;
    if(!reduced && n-left-B.rank<=Math.Min(220,21000000/n)){
     // At most 21 million residual coordinates. Eliminate in descending
     // pivot order so all old expressions use only the free variables.
     B.refresh(true);reduced=true;last=B.rank;
    } else if(B.rank>=last+2500 && B.fill>30000){B.refresh();last=B.rank;}
    if(j%30000==29999)log(j+1,B.rank,B.steps,B.fill);
   }
   log("cap",cap,B.rank,B.steps,B.fill,leftrows);
    B.refresh();if(B.rank==n-left)break;
   }
   log("rank",B.rank,"gap",n-left-B.rank,B.steps,B.fill);
   if(B.rank!=n-left)throw new Exception("inconclusive");
  }
 }
}
