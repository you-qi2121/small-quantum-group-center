"""Generate the educational rank-two dot-orbit data from reflection formulas."""
from pathlib import Path
import json
R=Path(__file__).resolve().parents[1]
# Independently compute rank-two dot orbits, using alpha short in B2 and G2.
examples=[]
for typ,q,N,rho2 in [('A2',1,3,(2,2)),('B2',2,4,(4,3)),('G2',3,6,(10,6))]:
 def act(word,v):
  a,b=v
  for c in reversed(word):
   a,b=(-a+q*b,b) if c=='s' else (a,a-b)
  return a,b
 rows=[]
 for k in range(N+1):
  words=[''] if k==0 else [('st'*N)[:k]] if k==N else [('st'*N)[:k],('ts'*N)[:k]]
  for word in words:
   x,y=act(word,rho2); d=(x-rho2[0],y-rho2[1]);assert all(t%2==0 for t in d)
   rows.append({'length':k,'word':word or 'e','weight':[t//2 for t in d]})
 assert len({tuple(x['weight']) for x in rows})==2*N
 assert act(('st'*N)[:N],rho2)==act(('ts'*N)[:N],rho2)==tuple(-x for x in rho2)
 examples.append({'type':typ,'q':q,'N':N,'rho_twice':list(rho2),'terms':rows})
(R/'data/bgg_rank_two.json').write_text(json.dumps({'convention':'s=s_alpha, t=s_beta; alpha short in B2 and G2; pairs are simple-root coordinates of w(rho)-rho. Educational examples, not new center certificates.','examples':examples},indent=2)+'\n',encoding='utf-8')
