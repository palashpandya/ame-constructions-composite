# A Bell basis for the ten-level coupling

Bell10.txt contains twelve binary stabilizer rows, two successive logical Pauli pairs X₁,Z₁,X₂,Z₂, fourteen quinary stabilizer rows and a logical Weyl pair. Each row has fifteen X entries and fifteen Z entries. The logical dimensions are eight and five. The two displayed qubits have a further qubit as multiplicity. Use Hermitian Pauli representatives, and the five-level conventions of five.md.

Take a Bell basis f₀,…,f₃ on the two displayed qubits, that is, a joint eigenbasis of X₁X₂ and Z₁Z₂. With ζ a primitive fifth root of unity form

    v_j = (1/2) Σ_{k=0}³ ζ^(jk) f_k,    j=0,…,4.

Pair v_j with the j-th vector of any orthonormal basis of the five-level code. Use the uniform mixture of these five products and tensor with the normalized identity on the remaining qubit. The rank is ten since the products are orthogonal. The quinary marginal is flat and the five qubit-pair projectors average to I/4 by fifth-root orthogonality.

Each projector has diagonal entries 1/4 in the Bell basis. Thus every traceless diagonal Pauli has zero coefficient in each branch. The three omitted labels are the two generators and their product, or equivalently the equal nonzero Pauli labels on the two qubits. All remaining nonconstant terms involve a traceless quinary operator and one of the twelve unequal Pauli labels. The verifier checks each of the twelve separately. Whenever the quinary logical extension loses independence on a complement, all twelve binary labels are individually independent of the stabilizers there. Every base stabilizer also restricts independently. This gives seven-uniformity by the same Pauli expansion as in five.md.

Compile bell10.cpp with C++20 and assertions, with verify.cpp present. Read Bell10.txt on standard input. The verified 11-level parent gives AME(15,110).

Across the 6,435 cuts, at least one of the twelve active labels can survive on 900 cuts. The five-level code can leak on 166 other cuts. On seven of those 166 the full binary extension by both pairs loses independence. Omitting the three diagonal terms is essential to this test.

The five v_j overlap. It is the five-level basis that makes their products orthogonal. Since the rank is ten, it fits in the eleven orthogonal conditional branches of the eight-uniform parent AME(16,11). See parent11.txt, parent11.cpp and the graph formula in parent11.md.
