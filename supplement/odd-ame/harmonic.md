# Nine real product vectors on three logical qubits

Six216.txt has the frames.md row convention. Its header gives b=1, h=11, g=14, k=6, l=2. The six appended binary operators are three successive Pauli pairs (X,Z). The two appended commuting ternary operators label nine sectors, in any fixed order. The remaining multiplicities are eight and three. Put normalized identities on them.

For sector j, with 0 ≤ j < 9, use the product of the three real unit qubit vectors

    cos(π 2^r j / 9) |0⟩ + sin(π 2^r j / 9) |1⟩,    r = 0,1,2.

Give the nine sectors equal weights. The corresponding one-qubit projector is half the sum of I, cos(2π 2^r j/9) Z and sin(2π 2^r j/9) X. Every nonconstant tensor coefficient is a linear combination of ninth-root characters with frequencies ε₀ + 2ε₁ + 4ε₂, where each ε is zero or ±1 and at least one is nonzero. The largest term exceeds the sum of the smaller ones. Thus every such frequency has absolute value between one and seven. Averaging over j kills them all. The binary marginal is flat and the ternary marginal is flat by the sector weights. There are nine orthogonal rank-one active blocks, hence rank 9·8·3 = 216.

Every binary label occurring in a mixed term uses at most one axis per qubit. For each of the eight choices of one axis per pair append those three directions to the binary stabilizer. On each eight-set, the verifier checks independence of both base stabilizers on the complement. If the ternary extension loses independence, each of the eight binary extensions stays independent. The stabilizer expansion therefore kills all nonconstant terms as in frames.md. The eight possible binary leakage counts are 884,806,1200,984,1084,856,1088,1058. None overlaps the 175 ternary leakage sets. Compile harmonic.cpp with C++20 and read Six216.txt on standard input.

Both fields have width 17. The ternary sectors give the block orthogonality even though the qubit vectors need not be orthogonal. Six216.txt SHA-256 is cd312beacc3defd7b1a0c436ce0e6e06c313c5afefaf64a8eb5f8aea62c2eb10.
