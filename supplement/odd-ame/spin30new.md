# A rank-eight seven-uniform state at thirty levels

Spin30.txt lists, in order, twelve binary stabilizer rows and two logical Pauli pairs B,U, thirteen ternary stabilizer rows and one logical Weyl pair A followed by three directions on D, then fourteen quinary stabilizer rows and one logical pair Q. Each row has fifteen X entries and fifteen Z entries. Normalize phases as in five.md. Logical pairs may be oriented by rescaling their second vector. The code dimensions are eight, nine and five.

The three D directions commute with A. Their span modulo the stabilizer has dimension two and they are pairwise noncommuting. Choose the missing fourth line as the clock direction. On the qubit B and qutrit D put the rank-two state (I−H)/6 of spin.md. Its marginals are flat. Each nonconstant term involves B and one of the three D directions, because all spin matrices have zero diagonal in that clock basis.

On the remaining active systems use a six-by-five coupling. Purify the uniform distribution on the six UA basis vectors by pairing index i with

    √((5−i)/5) |i,0⟩ + √(i/5) |i−1,1⟩

on Q and an auxiliary qubit for i from zero through five, omitting zero terms. Trace out that qubit. The UA and Q marginals are flat and the density has rank two. Its nonconstant terms involve Q and at least one of U,A. The unused binary qubit is maximally mixed. Thus the product has rank 2·2·2=8.

On each of the 6,435 seven-sets the three stabilizers restrict independently to the complement. Say that a set of logical directions leaks if appending it destroys that independence. This includes all possible representatives obtained by multiplication by stabilizers. The B pair and any individual D direction never leak together. When Q leaks, neither U nor A leaks. These conditions kill all terms from one coupling alone. For a product of two nonconstant terms the ternary label is nonzero and lies in the span of A and one D direction with nonzero D component. On the 114 cuts where Q and some such extension both leak, the full B,U extension stays independent. The binary label has a nonzero B component and so the product vanishes under reduction as well. This proves seven-uniformity.

Compile spin30new.cpp with verify.cpp present and assertions enabled, then read Spin30.txt on standard input. The counts for B, the union over D directions, A, Q and U are 135, 401, 668, 174 and 135. With the checked AME(16,11) from parent11.txt this gives AME(15,330). Pair the eight eigenvectors weighted by square roots of their eigenvalues with eight normalized conditional vectors of the parent. Their seven-site cross reductions vanish, and their diagonal reductions are flat.

Each factor has flat nonzero spectrum, so all eight weights are 1/8. A parent dimension at least eight suffices when that parent exists. The parent at eleven is the graph construction explained in parent11.md. Its matrix in parent11.txt passes the 12,870 cross-block tests of parent11.cpp. Trace orthogonality applies separately to every prime factor, so a supported product must be the identity outside the retained set in all three factors.

## The same binary and ternary rows at 42 levels

Spin42.txt keeps the first 34 rows and replaces the final sixteen rows with a seven-level code of dimension seven. Exchange the roles in the six-by-five coupling. Pair the seven basis states of Q with the following orthonormal vectors on UA and an auxiliary qubit, using equal amplitudes 1/√7,

    √((6−i)/6) |i,0⟩ + √(i/6) |i−1,1⟩,    0 ≤ i ≤ 6,

omitting zero terms. UA index k receives weight ((6−k)+(k+1))/42 = 1/6. The auxiliary qubit has equal diagonal weights with zero off-diagonal entries. Tracing it out gives rank two, with the same restriction on nonconstant terms as before. Thus the product again has eight equal weights. The test in spin42.cpp finds 84 sets where Q leaks and 61 requiring the joint B,U check, with no violations. This proves a rank-eight seven-uniform state at 42 levels and gives AME(15,462) using the same parent.

Compile both checkers with -std=c++20 and assertions enabled. Input SHA-256 digests follow.

b19927e5677e8c2c655233294cc5498525a0a2e1a7e014ba7100ce527b3749ef  Spin30.txt
a04ebc2012d3e3391568775141fe184cc1a937994bef6be506e2941e30748e5e  Spin42.txt
