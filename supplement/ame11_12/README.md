# An explicit AME(11,12) state

Run `bash test.sh` here with GNU C++20, OpenMP and Python 3. No external
data or Python packages are needed. See replay.log for the expected output.
For eleven digits in 0 through 11 use `state.amplitude(digits)`. Internally,
`state.coefficient` returns the magnitude and a phase exponent modulo six.
Each site digit is x + 3y, with x ternary and y a four-level symbol.

## Ternary factor

Read ternary.txt as a generator matrix G over F9. The digit a + 3b denotes
a + ib, with i² = −1. Its systematic rows generate a Hermitian self-orthogonal
code C of dimension five. Put ω = exp(2πi/3), and define

    D(a+ib) |x> = ω^(2a·b + b·x) |x+a>,
    P = 3^(-10) Σ_{u in C} D(u).

The symplectic pairing vanishes on C, so the displacement operators multiply
without phases there. Only the identity contributes to the trace. Thus P is
an orthogonal projector of rank three. The symplectic dual agrees with the
Hermitian dual since C is closed under multiplication by i.

Set v = (0,0,0,0,0,1,0,0,0,1,0). For j = 0,1,2 take t_j = 81 P|jv>.
The real parts of C span eight dimensions over F3. The nine elements with
zero real part fix each |jv>, and the three translation cosets are disjoint.
Hence each t_j has 6561 nonzero coefficients of magnitude 1/81. The replay
expands all 59049 terms of the projector on each representative to check this
directly against the row reduction in state.py.

## Four-level factor

Write F4 = {0,1,w,w+1} in that order, with w² = w+1. Use the symmetric
circulant W with first row 00012222100 from Firsching and Zuzic (2026),
as in the v2 manuscript, Appendix H. Let Tr(z) = z + z².
Take e = (1,2,3,2,0,2,1,2,0,0,0) in digit notation, and c_j = 0,1,w
respectively. The graph states have amplitudes

    <y|q_j> = 2^(-11) (-1)^Tr(Σ_{a<b} W_ab y_a y_b + c_j e·y).

They are orthogonal by character orthogonality. The replay checks every
linear and quadratic term in the binary phase polynomial for each j by
evaluating it on vectors of weight one and two. The constant term is zero.

## Proof

Take Ψ = Σ_j t_j ⊗ q_j / √3, grouping the two factors site by site.
On any five sites A the diagonal terms give I/12⁵. Indeed, P/3 reduces
to I/3⁵ because C has minimum weight six. Each q_j reduces to I/4⁵
because the nonzero graph labels (u,Wu) have minimum weight six.

For j distinct from k, a ternary Pauli supported on A can have a nonzero
matrix element between t_j and t_k only if a nonzero dual word is supported
on A. Otherwise the Pauli either fails to commute with
a stabilizer or acts as the identity. On the other factor, the graph phase
formula and the character sum over y require a label

    (u, Wu + (c_j − c_k)e)

supported on A. The nonzero scalar can be divided out. The two conditions
hold on 30 and 105 five-sets respectively, with empty intersection. Thus
on every A at least one reduced transition vanishes by Pauli completeness.
This proves the claim on all 462 cuts and hence on all smaller sets.

verify.cpp counts supports by full enumeration, including all three shifts.
Changing the shift to integer 1 produces 18 intersections and fails the
sufficient test. Independently, replay.cpp checks that G restricted to the
complement has rank five, and the graph crossing matrix W[A,Aᶜ] has rank
five. A dual word exists exactly when G restricted to A loses rank. The
shifted label exists exactly when adjoining e restricted to Aᶜ as a row to
the crossing matrix leaves rank five. These two events never coincide.

This avoids the requirement of a three-dimensional four-level code
correcting every five-site erasure. Only the 30 specified erasures need
vanishing off-diagonal terms from that factor.
