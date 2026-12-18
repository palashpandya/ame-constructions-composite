# Coupling a five-level logical system at 15 parties

The first code uses one qutrit or two qubits per site. The second uses a five-level system per site. Each text file lists first the rows of the first code, then those of the second, x coordinates before z, in blocks of 15 per coordinate. Use Hermitian qubit Paulis, and for odd p use D(x,z)=ω^((x·z)/2) X^x Z^z, with division in the field.

| File | First field | First stabilizer rows | First logical rows | Second stabilizer and logical rows | Local dimension | Rank |
|---|---|---|---|---|---|---|
| Fifteen.txt | 3 | 13 | 2 | 14 and 2 | 15 | 9 |
| Twenty.txt | 2 | 28 | 4 | 14 and 2 | 20 | 2 |

The logical rows are X operators followed by matching Z operators, up to rescaling for the commutation phase. For each of 6435 seven-sets the verifier checks independence of each stabilizer restricted to the complement, so the normalized projectors are seven-uniform. In at least one field this independence persists after adding all listed logical rows. Thus any coupling of the indicated logical systems with flat marginals works. Indeed, expand in Weyl operators. Only the identity and terms nontrivial on both factors occur, and every such mixed term times any stabilizers has a nonidentity operator outside the seven-set. For Fifteen.txt the ternary logical qutrit has a spectator qutrit, taken independently maximally mixed. The other logical algebras have multiplicity one.

Let A denote the first active logical system, Q the five-level one and E an auxiliary system. In A⊗E choose five orthonormal vectors v_i. Purify their normalized projector with Q by summing v_i⊗|i⟩/√5 and discard E. This gives Q marginal I/5.

* For Fifteen.txt use A,E of dimensions 3,3. Choose five distinct generalized Bell vectors, each with flat marginals. The rank after discarding E is three and the spectator gives rank nine.
* For Twenty.txt use A,E of dimensions 4,2. For i=0,...,4 take v_i=√((4−i)/4)|i,0⟩+√(i/4)|i−1,1⟩, omitting zero terms. The supports are disjoint. Each A index has total weight 5/4 before normalization and E is flat, giving rank two.

A rank R state lifts to AME(15,dq) for each available AME(16,q) with q≥R by Theorem 1 of the article. No pure AME(15,5) is assumed.

The field with independent extended rows may vary from one seven-set to the next. Scalar phases never change support. The parent dimensions used here are all products of odd prime powers at least nine and powers of two at least sixteen, subject to q≥R.
