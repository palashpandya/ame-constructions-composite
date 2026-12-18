# A pure state on fifteen systems of dimension 28

Use the construction of translate35.md with four branches. Pure28.txt has 28 commuting binary stabilizer rows, four binary logical rows X₁,X₂,Z₁,Z₂, fifteen independent commuting seven-level rows and a nonzero syndrome y. Each binary row uses two X blocks followed by two Z blocks, each of length 15. The other rows use one X and one Z block. Take Hermitian Pauli representatives in characteristic two. The binary code has dimension four on fifteen pairs of qubits. Its two logical pairs generate the full matrix algebra on that code, as follows by their commutations and the four one-dimensional joint eigenspaces of Z₁,Z₂.

For any orthonormal code basis e₀,…,e₃, a common eigenstate g of the seven-level rows and a displacement W with generator syndrome y, take

    (1/2) Σ_{j=0}^3 e_j ⊗ W^j g.

Every retained seven-set gives a flat diagonal sum because all four translates have the same flat reduction and the normalized binary code projector has flat reduction. A nonzero difference of indices stays nonzero modulo seven. The cross terms thus vanish outside the 777 sets on which the syndrome belongs to the local column span. On each of those 777 sets, the binary stabilizer together with all four logical rows restricts independently to the complement. Consequently each traceless matrix unit on the code reduces to zero there, by expansion in the nonidentity logical Paulis times the code projector. This proves AME(15,28).

Compile translate28.cpp with C++20 and assertions enabled and read Pure28.txt on standard input. It checks all 6,435 cuts. The binary extension loses independence on 272 sets, disjoint from the 777 sets above.
