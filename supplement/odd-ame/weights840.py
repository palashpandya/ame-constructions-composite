"""Integer certificate for the logical experiment in bridge840.md."""
A=(35,35,35,1,5,15,0)
B=(34,30,20,3,10,29,0)
C=(32,25,6,0,0,0,0)
planes=(((0,4),(0,4),(2,3)),((1,6),(2,3),(0,4)),((2,3),(5,6),(1,5)))
line=(5,1,6)
lists=(A,B,C)
for j,L in enumerate(lists):
    assert min(L)>=0
    assert sorted([i for plane in planes for i in plane[j]]+[line[j]])==list(range(7))
assert sum(L[i] for L,i in zip(lists,line))==45
for plane in planes:
    pieces=[(L[i],L[j]) for L,(i,j) in zip(lists,plane)]
    assert sum(x+y for x,y in pieces)==90
    sides=[abs(x-y) for x,y in pieces]
    assert 2*max(sides)<=sum(sides)
assert sum(A)==sum(B)==126 and sum(C)==63
assert A[6]==B[6]==0 and sum(C[3:])==0
assert all(A[i]==A[3+i]+B[i]==B[3+i]+C[i]==35 for i in range(3))
# Two vectors within each repeated d block have nonproportional squared norms.
assert A[3]*B[1]!=A[4]*B[0] and B[3]*C[1]!=B[4]*C[0]
print("Bridge840 weights, plane triangles and marginal counts passed")
