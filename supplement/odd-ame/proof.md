For odd n with k=floor(n/2), take commuting independent binary and ternary stabilizer generators of ranks h and g. Here rank of a generator list means the number of independent rows. Let E and F denote their common +1 projectors, with dimensions b=2^(n−h) and t=3^(n−g). Use the Hermitian binary Paulis i^(x·z) X^x Z^z, and ternary D(x,z)=ω^(2 x·z) X^x Z^z for ω=exp(2πi/3). Let A,B be anticommuting binary Paulis in the normalizer, Q an order-three ternary Weyl in its normalizer. Define C=(Q+Q†)/2, S=(Q−Q†)/(2i). Set

ρ = (E⊗F)(I + A⊗C + B⊗S)/(bt).

The two summands in H=A⊗C+B⊗S anticommute. Since C²+S²=I we have H²=I. It preserves E⊗F. Conjugation by the binary product AB reverses H and preserves the support. Thus both eigenvalues have multiplicity bt/2 on the support. The density has unit trace and is uniform on rank bt/2.

For each k-set require the stabilizer rows to retain full rank on the complement, separately for both fields. Also require that whenever Q restricted to the complement lies in the span of the restricted ternary rows, neither A nor B restricted there lies in the corresponding binary span. Expanding the projectors, these conditions remove every nonidentity term of ρ from the marginal, including the Q† terms. Therefore ρ is k-uniform after grouping by site.

For any AME(16,q) parent, condition on the reference party. Its normalized conditional vectors v_i satisfy Tr_complement |v_i⟩⟨v_j| = δ_ij I/q^7 on every seven-set. For a seven-uniform seed of rank R ≤ q, pair each eigenvector with a different parent vector and use the square root of its eigenvalue as the amplitude.
