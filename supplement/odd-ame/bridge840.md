# Five weighted branches give AME(15,840)

Start with the five branches of Pure40.txt from translate.md. Write them as e_j ⊗ g_j with e_j an orthonormal basis of the five-level code and g_j the eight-level translates, for j from 0 to 4. Use the same permutation on both factors, sending original site i to P[i]. A seven-set is red if the five-level logical extension loses independence on its complement. The two-factor cross reductions vanish on every cut. Off red sets each branch has flat reduction. Partial traces factor across the four local factors. The eight-level translates always have flat reductions. On red sets averaging the five code projectors gives the normalized code projector, whose reduction is flat by independence of the fourteen quinary stabilizer rows on the complement.

## Logical systems on three and seven levels

Bridge840.txt lists thirteen ternary stabilizer generators followed by D,Z,X, then fourteen seven-level stabilizer generators and a logical Weyl pair, then the zero-based permutation P of fifteen sites. All generator rows give X followed by Z. Use the displacement phases of five.md. The ternary code has dimension nine with basis |d,a⟩ for the joint eigenspaces of D,Z, indexed by d,a in {0,1,2}. X commutes with D and, after rescaling, shifts the Z label. The span of D,Z supplies all diagonal operators and D,Z,X supply all operators preserving d, by the Weyl basis on a and the three spectral projections of D. The seven-level code has dimension seven. Use the following three lists of eigenvalues on this latter space.

    A = (35,35,35, 1, 5,15,0)
    B = (34,30,20, 3,10,29,0)
    C = (32,25, 6, 0, 0, 0,0)

There are positive semidefinite matrices with these ordered eigenvalue lists and sum 45 I₇. To see this, use three orthogonal two-dimensional spaces and one line. The following entries are indices starting at zero in the respective lists.

| Space | A | B | C |
|---|---|---|---|
| first | 0,4 | 0,4 | 2,3 |
| second | 1,6 | 2,3 | 0,4 |
| third | 2,3 | 5,6 | 1,5 |
| line | 5 | 1 | 6 |

On the line the entries sum to 45. On each plane their combined trace is 90 and the absolute eigenvalue differences are (30,24,6), (35,17,32), (34,29,25). Each triple is the side lengths of a triangle, possibly degenerate. Take planar vectors of these lengths summing to zero. For each matrix use half its pair sum times I plus half its vector components times the Pauli matrices X,Z. These real symmetric matrices have the prescribed eigenvalues and sum to 45 I on that plane. Denote corresponding orthonormal eigenbases by a_i, b_i, c_i respectively, with indices in the original order.

## The five unit vectors

For a list L and corresponding eigenbasis v, put

    F(L,v,d,k) = Σ_{a=0}² √(L[k+a]) |d,a⟩ ⊗ v_{k+a}.

Write A₀,A₁,B₁,B₂,C₂ for F(A,a,0,0), F(A,a,1,3), F(B,b,1,0), F(B,b,2,3), F(C,c,2,0), respectively. Then the five normalized vectors are

    (A₀ ± A₁)/√126,  (B₁ ± B₂)/√126,  C₂/√63.

Each ternary marginal is diagonal by orthogonality within the corresponding eigenbasis. The average density ρ of these five vectors is the sum of the five unscaled outer products divided by 315, since the opposite signs cancel. It therefore preserves d. Its ternary marginal is I₉/9 because each basis entry receives weight 35 from the lists. Its seven-level marginal is I₇/7 by the matrix sum.

## The physical tests

All base stabilizers restrict independently to each eight-site complement. Appending D,Z,X on the ternary side can destroy independence on 2,112 seven-sets. Appending the seven-level pair does so on 69 sets. These lists are disjoint. Since ρ preserves d and both marginals are flat, its only nonconstant terms involve both a ternary operator in the indicated algebra and a nonidentity seven-level Weyl. Thus its encoded image is seven-uniform of rank five at dimension 21.

The 192 red sets avoid both the 69 sets and the 670 sets where appending D,Z destroys independence. Therefore on red sets each individual φ_j has flat encoded reduction. The seven-level factor kills all its traceless terms, leaving the diagonal ternary marginal whose traceless terms also vanish. The pure state

    (1/√5) Σ_{j=0}⁴ e_j ⊗ g_j ⊗ φ_j

now has flat seven-site reductions. Off the red sets the first two factors have identical branch reductions and we use ρ. On red sets the last two factors have identical branch reductions and we average the first two. Each cross term vanishes by Pure40 regardless of the added factors. This proves AME(15,840).

Compile bridge840.cpp with C++20 and assertions enabled. Read Bridge840.txt on standard input with Pure40.txt in the working directory. The Pure40 checks in run.sh independently certify the unpermuted input. A common permutation preserves every cross-reduction condition.

The five unscaled vectors are independent. Distinct d blocks are orthogonal. Within the d=1 and d=2 blocks the two lists of squared coefficients are not proportional, so the two vectors in each are independent. Thus the rank at dimension 21 is exactly five. The proof at 840 uses the displayed ensemble directly. It does not require the five normalized vectors to be orthogonal. The integer checks for the weights are in weights840.py.

The run.sh checks of Pure40.txt must also pass, since bridge840.cpp reads only its quinary rows. Its SHA-256 digest is 703d33c9e4d396e66d8f26821e5cd1cfd95631cb78a57b043c55215d48451daf.
