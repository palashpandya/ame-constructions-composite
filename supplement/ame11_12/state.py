"""Coefficients of a normalized AME(11,12) state. Standard library only."""
import cmath
from pathlib import Path
from itertools import product

G=[list(map(int,l.split())) for l in Path(__file__).with_name('ternary.txt').read_text().splitlines()]
M=[v for r in G for v in [[a%3 for a in r]+[a//3 for a in r],[-(a//3)%3 for a in r]+[a%3 for a in r]]]
k=0
piv=[]
for j in range(22):
 i=next((i for i in range(k,10) if M[i][j]),None)
 if i is None:continue
 piv.append(j)
 M[k],M[i]=M[i],M[k]; M[k]=[x*M[k][j]%3 for x in M[k]]
 for i in range(10):
  if i!=k:M[i]=[(a-M[i][j]*b)%3 for a,b in zip(M[i],M[k])]
 k+=1
assert len(piv)==10 and sum(j<11 for j in piv)==8
dot=lambda x,y:sum(a*b for a,b in zip(x,y))
assert all((dot(r[:11],s[11:])-dot(r[11:],s[:11]))%3==0 for r in M for s in M)
v=next(u for u in product(range(3),repeat=11) if any(u) and not any(u[i] for i in piv[:8]) and all(dot(r[11:],u)%3==0 for r in M[8:]))
e=list(map(int,'12320212000'))
w=list(map(int,'00012222100'))
mul=[[0,0,0,0],[0,1,2,3],[0,2,3,1],[0,3,1,2]]
def coefficient(digits):
 """Return (magnitude, exponent of exp(2 pi i/6)). Site digit = ternary + 3*ququart."""
 assert len(digits)==11 and all(0<=d<12 for d in digits)
 x=[d%3 for d in digits];y=[d//3 for d in digits]
 r=[sum(x[piv[i]]*M[i][j] for i in range(8))%3 for j in range(22)]
 t=next((a for a in range(3) if all((x[j]-r[j]-a*v[j])%3==0 for j in range(11))),None)
 if t is None:return (0,0)
 b=(2*dot(r[:11],r[11:])+t*dot(v,r[11:]))%3
 q=0
 for i in range(11):
  q^=mul[mul[t][e[i]]][y[i]]
  for j in range(i+1,11):q^=mul[w[j-i]][mul[y[i]][y[j]]]
 return (1/(3**4.5*2**11),(2*b+3*(q>>1))%6)
def amplitude(digits):
 m,h=coefficient(digits)
 return m*cmath.exp(1j*cmath.pi*h/3)
if __name__=='__main__':
 print('v',v,'pivots',piv)
 for j in range(3):print(j,coefficient([j*x+3 for x in v]))
