"""Feed ternary coefficients and a graph phase basis to replay.cpp."""
import state as s
def emit(x,y):
 m,h=s.coefficient([a+3*b for a,b in zip(x,y)])
 assert m==0 or abs(m*m*3**9*4**11-1)<1e-14
 print(h if m else -1)
for x in s.product(range(3),repeat=11):emit(x,[0]*11)
for j in range(3):
 for i in range(22):
  for k in range(i,22):
   y=[0]*11
   y[i//2]|=1<<(i%2)
   y[k//2]|=1<<(k%2)
   emit([j*a for a in s.v],y)
