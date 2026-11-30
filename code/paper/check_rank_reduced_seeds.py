"""Independent exact physical-error/cut audit and cyclotomic PSD/rank checks.
Rebuild all supported normalizer errors from stabilizer commutators, not producer status.
"""
import sys,json,itertools,collections,math,functools
from fractions import Fraction as F
from pathlib import Path
sys.dont_write_bytecode=True
if sys.flags.optimize:raise RuntimeError('Run without -O')
H=Path(__file__).resolve().parents[2]/"data/paper"
# Independent inverse-free prime-field elimination/nullspace.
def null(a,p,n):
 a=[list(row) for row in a];pivot=[];i=0
 for j in range(n):
  h=next((h for h in range(i,len(a)) if a[h][j]%p),None)
  if h is None:continue
  a[i],a[h]=a[h],a[i]
  for h in range(len(a)):
   if h!=i:
    z=a[h][j]%p;v=a[i][j]%p;a[h]=[(v*x-z*y)%p for x,y in zip(a[h],a[i])]
  pivot.append(j);i+=1
  if i==len(a):break
 free=[j for j in range(n) if j not in pivot];out=[]
 for j in free:
  v=[0]*n;v[j]=1
  for h,k in enumerate(pivot):v[k]=-a[h][j]*pow(a[h][k]%p,-1,p)%p
  out.append(v)
 return out

def lincomb(rows,c,p,n):return [sum(v*row[j] for v,row in zip(c,rows))%p for j in range(n)]
def tuplespan(rows,p,n):return [lincomb(rows,c,p,n) for c in itertools.product(range(p),repeat=len(rows))]
def independent_cut(G,M,p,A):
 n=len(G);k=len(A);kap=len(M);U=null(M,p,n);S=[v+[sum(v[i]*G[i][j] for i in range(n))%p for j in range(n)] for v in U]
 # Errors X^x Z^z supported on A and commuting with every stabilizer.
 equations=[[s[n+a] for a in A]+[-s[a]%p for a in A] for s in S]
 K=null(equations,p,2*k);out={};labelspace={tuple(lincomb(M,c,p,n)):c for c in itertools.product(range(p),repeat=kap)}
 for e in tuplespan(K,p,2*k):
  x=[0]*n;z=[0]*n
  for i,a in enumerate(A):x[a]=e[i];z[a]=e[k+i]
  shift=tuple((z[j]-sum(G[i][j]*x[i] for i in range(n)))%p for j in range(n));alpha=labelspace[shift];eta=tuple(sum(row[j]*x[j] for j in range(n))%p for row in M)
  cl=eta+alpha
  if not any(cl):assert not any(x+z), 'Low-weight nonidentity stabilizer: identity projector is not uniform'
  out[cl]=(x,z)
 return out
# Q(i,omega3), basis1,i,omega3,i*omega3. No floating point.
ZERO=(F(0),)*4;ONE=(F(1),F(0),F(0),F(0))
def plus(a,b):return tuple(x+y for x,y in zip(a,b))
def neg(a):return tuple(-x for x in a)
def times(a,b):
 out=[F(0)]*4
 for j,x in enumerate(a):
  if not x:continue
  for k,y in enumerate(b):
   if not y:continue
   ii=(j%2+k%2);ww=(j//2+k//2);sgn=-1 if ii>=2 else 1;ii%=2
   for wp,fac in ([(ww,1)] if ww<2 else [(0,-1),(1,-1)]):out[ii+2*wp]+=x*y*sgn*fac
 return tuple(out)
def conj(a):
 # i->-i, omega->-1-omega.
 return (a[0]-a[2],-a[1]+a[3],-a[2],a[3])
@functools.lru_cache(None)
def phase(i,w):
 i%=4;w%=3
 a=[F(0)]*4;a[i%2]=F(-1 if i%4>=2 else 1);v=tuple(a)
 if w%3==1:v=times(v,(0,0,1,0))
 if w%3==2:v=times(v,(-1,0,-1,0))
 return v
ALPHA=(F(2,3),F(0),F(1,3),F(0))
def monomial(v,kb,kt,basis,index):
 eb,ab=v[:kb],v[kb:2*kb];et,at=v[2*kb:2*kb+kt],v[2*kb+kt:];out=[]
 for a,b in basis:
  aa=tuple((x+y)%2 for x,y in zip(a,ab));bb=tuple((x+y)%3 for x,y in zip(b,at));ii=sum(x*y for x,y in zip(eb,ab))%2+2*sum(x*y for x,y in zip(eb,a));ww=-sum(x*y for x,y in zip(et,b))
  out.append((index[(aa,bb)],phase(ii,ww)))
 return out

def compose(a,b):return [(a[j][0],times(v,a[j][1])) for j,v in b]
def adjoint(a):
 out=[None]*len(a)
 for j,(i,v) in enumerate(a):out[i]=(j,conj(v))
 return out

def run():
 inputs=[json.loads((H/name).read_text())['input'] for name in ['seed_rank64.json','seed_rank96.json']];results=[]
 for c in inputs:
  n=c['N'];kb=len(c['binary']['M']);kt=len(c['ternary']['M']);K=c['support_dimension'];seed=json.loads((H/('seed_rank64.json' if n==13 else 'seed_rank96.json')).read_text());V=seed['filters'];m=len(V);D=set();cutcount=0
  for A in itertools.combinations(range(n),n//2):
   b=independent_cut(c['binary']['Gamma'],c['binary']['M'],2,A);t=independent_cut(c['ternary']['Gamma'],c['ternary']['M'],3,A);D.update(x+y for x in b for y in t);cutcount+=1
  basis=list(itertools.product(itertools.product(range(2),repeat=kb),itertools.product(range(3),repeat=kt)));index={v:i for i,v in enumerate(basis)};I=[(j,ONE) for j in range(K)];W=[monomial(v,kb,kt,basis,index) for v in V]
  for w in W:
   p=I
   for _ in range(6):p=compose(p,w)
   assert p==I
  assert all(compose(w,v)==compose(v,w) for w in W for v in W)
  # Exact trace of every joint group word verifies equal joint spectral multiplicities.
  for h in itertools.product(range(6),repeat=m):
   p=I
   for w,k in zip(W,h):
    for _ in range(k):p=compose(p,w)
   tr=ZERO
   for j,(i,v) in enumerate(p):
    if i==j:tr=plus(tr,v)
   assert tr==((F(K),0,0,0) if not any(h) else ZERO)
  vals=[]
  for j in range(6):
   z=phase(2*j,2*j);val=plus(ONE,plus(times(ALPHA,z),times(conj(ALPHA),conj(z))));assert val[1:]==(0,0,0) and val[0]>=0;vals.append(val[0])
  assert vals==[2,1,0,0,1,2]
  eigen=[math.prod(vals[j] for j in js) for js in itertools.product(range(6),repeat=m)];rank=sum(v>0 for v in eigen)*(K//6**m);assert rank==seed['rank'];assert sum(eigen)*F(K//6**m,K)==1
  purity=sum(v*v for v in eigen)*F(K//6**m,K*K);assert purity==F(seed['purity'])
  # Multiply sparse exact cyclotomic density matrices, then literal Weyl expectations on every detected class.
  rho={(j,j):ONE for j in range(K)}
  for w in W:
   factor=[(I,ONE),(w,ALPHA),(adjoint(w),conj(ALPHA))];new={}
   for op,scalar in factor:
    for (i,j),v in rho.items():
     row,ph=op[i];key=(row,j);new[key]=plus(new.get(key,ZERO),times(scalar,times(ph,v)))
   rho={key:v for key,v in new.items() if v!=ZERO}
  rho={key:tuple(z/K for z in v) for key,v in rho.items()}
  assert all(conj(v)==rho.get((j,i),ZERO) for (i,j),v in rho.items())
  tr=ZERO
  for j in range(K):tr=plus(tr,rho.get((j,j),ZERO))
  assert tr==ONE
  failures=[]
  shifts=set()
  for i,j in rho:
   a,b=basis[i];aa,bb=basis[j];shifts.add(tuple((x-y)%2 for x,y in zip(a,aa))+tuple((x-y)%3 for x,y in zip(b,bb)))
  for cl in D:
   shift=tuple(-x%2 for x in cl[kb:2*kb])+tuple(-x%3 for x in cl[2*kb+kt:])
   if shift not in shifts:continue
   op=monomial(cl,kb,kt,basis,index);tr=ZERO
   for j,(i,ph) in enumerate(op):
    v=rho.get((j,i),ZERO)
    if v!=ZERO:tr=plus(tr,times(ph,v))
   want=ONE if not any(cl) else ZERO
   if tr!=want:failures.append((cl,tr));break
  assert not failures,failures
  results.append({'N':n,'passed':True,'all_cuts':cutcount,'independent_detected_classes':len(D),'literal_cyclotomic_Weyl_expectations':len(D),'rank':rank,'purity':str(purity),'joint_spectral_multiplicity':K//6**m,'literal_nonzero_logical_density_entries':len(rho),'stored_status_used':False})
  print('PASSED independent all-cut cyclotomic compression',results[-1],flush=True)
 result={'passed':True,'records':results,'field':'Exact Q(i,omega3), no floating acceptance','scope':'Two fixed physical product supports; spectral coupling gives pure AME with any parent q>=rank'}
 return result
if __name__=='__main__':
 print(json.dumps(run(),indent=2))
