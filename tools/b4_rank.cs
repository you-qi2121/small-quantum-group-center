// Ordered sparse elimination for B4, adapted from c4_sparse.cs.
// Only the full outgoing matrix after column selection proves the rank.
// See data/verification/b4/cartan.md.
using System;
using System.IO;
using System.Diagnostics;
using System.Collections.Generic;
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
  // Substitute normalized rows in descending pivot order so earlier
  // rows depend only on free coordinates at the end of each layer.
  public void refresh(){
   keys.Sort();
   for(int ii=keys.Count-1;ii>=0;ii--){
    int k=keys[ii];var p=pivot[k];if(p.Length==0)continue;
    id++;int m=0,j;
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
    fill+=n0-p.Length;
    if(fill>105000000)throw new Exception("fill limit");
    Pair[] t0=new Pair[n0];for(j=0;j<n0;j++)t0[j]=new Pair(loc[j],(int)(z[loc[j]]%P));pivot[k]=t0;
   }
  }
  static int[] lookup=new int[65536];
  static Sparse(){ for(int i=1;i<65536;i++)lookup[i]=(i%2==1)?0:lookup[i>>1]+1;}
  public Sparse(int[] ord){n=ord.Length;z=new long[n];loc=new int[n];seen=new int[n];order=ord;pending=new uint[(n+31)>>5];pivot=new Pair[n][];}
  public bool used(int i){return pivot[order[i]]!=null;}
  // Reduce in increasing pivot order. Fail on budget exhaustion.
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
     if(fill>100000000)throw new Exception("fill limit");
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
 public static void Main(string[] args){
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
   // A chooses columns to omit, never a rank certificate. Keep only
   // terms of least coarse grade in each incoming column as a heuristic.
   var fine=new int[n];
   using(var fg=new BinaryReader(File.OpenRead(args[0]+".fine"))){
       for(int h=0;h<n;h++)fine[h]=fg.ReadInt32();
       if(fg.BaseStream.ReadByte()!=-1)throw new Exception("extra grade");
   }
   var A=new Sparse(Order(modeA==1 ? g : fine,deg,modeA));
   for(int j=0;j<l;j++){
      if(aa[j].Length==0)continue;
      int min=int.MaxValue;
      foreach(Pair z in aa[j])min=Math.Min(min,g[z.k]);
      aa[j]=Array.FindAll(aa[j],z=>g[z.k]==min);
   }
   if(modeA==1)Array.Sort(aa,(x,y)=>x.Length-y.Length);
   else{
      var order=new long[l];
      for(int i=0;i<l;i++){
         int min=int.MaxValue;
         foreach(Pair z in aa[i])min=Math.Min(min,fine[z.k]);
         order[i]=(-(long)min<<32)+aa[i].Length;
      }
      Array.Sort(order,aa);
   }
   foreach(var v in aa){
      if(!A.insert(v,1000000))throw new Exception("incoming budget");
   }
   log("A",A.rank,A.steps,A.fill);
   if(A.rank!=left)throw new Exception("inc");
   for(int i=0;i<n;i++)if(A.used(i))foreach(var v in bc[i])if(v.x!=0)sizes[v.k]--;
   var rows=new Pair[r][];
   for(int j=0;j<r;j++)rows[j]=new Pair[sizes[j]];
   for(int i=0;i<n;i++){if(!A.used(i))foreach(var v in bc[i])if(v.x!=0)rows[v.k][--sizes[v.k]]=new Pair(i,v.x);bc[i]=null;}
   A=null;bc=null;aa=null;GC.Collect();
   // Keep all terms of every retained B column. Process each equation
   // at the greatest fine grade occurring in it. Short rows go first.
   g=fine;
   var B=new Sparse(Order(g,deg,modeB));
   var codes=new long[r];
   for(int j=0;j<r;j++){
      int max=int.MinValue;
      foreach(Pair v in rows[j])max=Math.Max(max,g[v.k]);
      codes[j]=((long)max<<32)+rows[j].Length;
   }
   Array.Sort(codes,rows);
   int ix=0;
   while(ix<r && B.rank<n-left){
     long tag=codes[ix]>>32;
     int end=ix+1;
     while(end<r && (codes[end]>>32)==tag)end++;
     for(int j=ix;j<end;j++){
       var row=rows[j];rows[j]=null;
       if(row.Length!=0 && !B.insert(row,10000000))throw new Exception("budget");
     }
     if(B.fill>10000 || (ix/2000!=end/2000))B.refresh();
     log("layer",tag,end,B.rank,B.steps,B.fill);
     ix=end;
   }
   log("rank",B.rank,"gap",n-left-B.rank,B.steps,B.fill);
   if(B.rank!=n-left)throw new Exception("inconclusive");
  }
 }
}
