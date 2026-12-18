# Coupling orthogonal Pauli translates

Let |g⟩ be an odd-party stabilizer AME on the first factor, b qubits per site. The verifier checks independence of the nb commuting stabilizer rows on every complement of a balanced cut S, which proves this claim. Append h binary Pauli labels u_i. For a bit string j let |g_j⟩ be the translate by a Hermitian Pauli with label Σ_i j_i u_i. The appended labels are independent modulo the stabilizer, so the translates are orthonormal by maximality of the stabilizer. Every translate is still AME by local unitarity.

On the other factor take a stabilizer code with a selected logical p-level system A and multiplicity space F. Use the paired logical Weyl rows as in five.md. Let |j,f⟩ denote encoded basis vectors. For each basis state f of F set

    |ψ_f⟩ = Σ_{j=0}^{p−1} |g_j⟩ ⊗ |j,f⟩ / √p,

using the binary digits of j, least significant first. Take the equal mixture over f. The vectors are orthonormal so its rank is dim F.

The verifier checks plain stabilizer independence in both fields on every complement. On each complement at least one field still has independent rows after adding all its listed extra labels. When the binary extension is independent, every off-diagonal |g_j⟩⟨g_k| vanishes under reduction to S. In fact each term in its stabilizer expansion has nonzero shift j XOR k modulo the generators and cannot be supported on S. The diagonal terms reduce to the same normalized identity. The other factor then contributes its normalized code projector reduced to S, also maximally mixed. When the other extension is independent, the averaged encoded matrix unit Σ_f |j,f⟩⟨k,f| / dim F reduces to δ_jk times the normalized identity, by expansion on A in Weyl operators times the code projector. This again leaves maximally mixed reductions. The choice of field can depend on S.

Each file gives nb binary stabilizers followed by h shift labels, then n−log_p(p dim F) stabilizer rows over the second field and two logical rows. The binary shifts need not normalize or commute with the first stabilizer. Rows are x then z in blocks of n per coordinate per half.

| File | n | b | h | p | dim F | Cuts checked in both fields | Binary extension fails | Other extension fails | Both fail |
|---|---|---|---|---|---|---|---|---|---|
| Pure40.txt | 15 | 3 | 3 | 5 | 1 | 6435 | 770 | 192 | 0 |
| Three24.txt | 17 | 3 | 2 | 3 | 9 | 24310 | 3000 | 190 | 0 |
| Three48.txt | 17 | 4 | 2 | 3 | 9 | 24310 | 1493 | 190 | 0 |

This gives AME(15,40) directly. For the two rank-nine examples apply Theorem 1 of the article with an available AME(18,q), q≥9. 

Both verifiers check that the second-field stabilizers commute, the two logical labels commute with every stabilizer and their mutual symplectic product is nonzero. Rescale one logical generator to use the standard Weyl phase. For example, choose any unit vector in the shared +1 eigenspace of the stabilizers and the encoded Z, then apply successive powers of the encoded X to get the p basis vectors. For nontrivial F start with an orthonormal basis of that eigenspace. The first state is the common +1 eigenvector of the listed Hermitian binary stabilizer generators. The phases of the translates are arbitrary because every off-diagonal term vanishes after tracing in one of the fields. Orthonormality of the encoded vectors already implies orthonormality of the ψ_f.

The programs pure.cpp and three.cpp eliminate the generator columns in the physical coordinate equations. Independently, cross.cpp eliminates physical coordinate columns in the generators and tests each binary shift combination modulo the restricted stabilizer. The results are identical. The rank-nine examples give AME(17,24q) and AME(17,48q), with the parent condition above.
