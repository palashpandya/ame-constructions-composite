# Nineteen parties and a bound for odd numbers of parties

Run `bash supplement/odd-ame-n19/check.sh` from the repository root with G++ (C++20) and Python 3.9 or later. The check uses only the standard libraries. It tests all 92,378 nine-sets for each layer, recomputes `joint.csv` and checks the three twenty-party parents on all 184,756 ten-sets each.

The pure states below give AME(19,16) and AME(19,504). The coverage rule gives $\operatorname{AME}(19,d)$ for every integer $d\ge 13{,}530{,}091$. Its 61,552 gaps for $d\ge2$ are dimensions left open by this rule. The last section gives a separate, general bound.

## Graph layers

For $n=2k+1$, call a state $k$-uniform if each $k$-site reduction is the normalized identity. This implies the same for smaller sets by tracing again. A pure such state is AME.

Each block of `graphs.txt` starts with $q,m$, followed by 19 rows of a symmetric zero-diagonal matrix $G$ and $m$ rows of $L$, all with 19 columns. In $\mathbb F_q$, $q=p^h$, the base-$p$ digits from least significant to most significant are the coefficients in ascending degree. Use $t^h+t+1$ at $q=4,8,16$ and $t^2+1$ at $q=9$. Sites start at zero.

With $\chi(z)=\exp(2\pi i\,\mathrm{Tr}_{q/p}(z)/p)$ and $a\in\mathbb F_q^m$, put

$$
 |g_a\rangle=q^{-n/2}\sum_x
 \chi\left(\sum_{i<j}G_{ij}x_i x_j+a^T Lx\right)|x\rangle .
$$

The sum is over $\mathbb F_q^n$. Full row rank of $L$ gives orthonormality by character orthogonality. For a retained $k$-set $A$ with complement $T$, write the two words as $(s,z),(t,z)$, with the **same** traced word $z$. Put $C=G_{T,A}$ and $u=s-t$. In the reduction of $|g_a\rangle\langle g_b|$ the internal quadratic terms on $T$ cancel. The remaining $z$-dependence is the character of $z^T(Cu+L_T^T(a-b))$, also in characteristic two. Thus the sum over $z$ contributes $q^{|T|}$ precisely when

$$
 Cu+L_T^T(a-b)=0,
$$

and zero otherwise, by translation of a nontrivial character.

* **Uniform input.** If $L_A$ is injective on $\ker C$, each surviving $u\ne0$ for $a=b$ has nonzero frequency $L_Au$. Averaging uniformly over $a$ kills it, leaving diagonal entries $q^{-k}$. This gives a seed of rank $q^m$. The checker carries $L_A^T$ through elimination on $C^T$ and checks that the kernel basis gives distinct images for all linear combinations.
* **Erasure.** If $[C\;\;L_T^T]$ has full column rank, the equation forces $u=0$ and $a=b$. The channel on this cut is $X\mapsto\mathrm{tr}(X)I/q^k$, including on off-diagonal matrix units. Call a cut defective for the layer if this stronger test fails.

## Pure states and coupled seeds

**16 levels.** Use $m=0$. The graph weights in order of shorter cyclic distance 1 through 9 are

    13 12 15 14 8 9 7 1 0

Every $C$ has rank 9. The uniform-input test thus applies to the single graph vector.

As a negative control take weights `10 15 8 5 1 14 4 13 1`. On sites `0 1 2 3 4 7 11 12 16` the cross block has rank 8 and kills `13 9 6 9 13 1 5 5 1`. Each kernel coset gives a $16\times16$ all-ones block divided by $16^9$, up to diagonal rephasing. Against $I/16^9$ the maximum absolute error is $16^{-9}$ and the relative error is 1 (entrywise maximum norm of the difference divided by the entrywise maximum norm of the reference). The Hilbert-Schmidt cosine is $1/4$ and the quantum relative entropy is $\log 16$.

**504 levels.** Use the layers at 7, 8 and 9 levels with $m=1$. In `couplings.json`, `permutation` and `nine` take old site numbers to physical site numbers at 8 and 9 levels. Leave 7 fixed. The defect sets have sizes 1,755, 1,130 and 735 and are pairwise disjoint. Before placement the first two have 95 common cuts.

With $W$ given by `weights`, group the three factors by site in the vector

$$
 \sum_{i=0}^6\sum_{j=0}^7 \sqrt{W_{ij}/504}\,
 |g^{(7)}_i\rangle |g^{(8)}_j\rangle |g^{(9)}_{(i+j)\bmod9}\rangle .
$$

The residue selects a field-element index, using integer addition. Any two indices determine the third, so tracing any two logical systems kills every cross term. The 56 positive weights sum to 504. The row, column and fixed-residue sums are 72, 63 and 56 throughout. Hence the one-system logical reductions are $I/7,I/8,I/9$. On every cut at least two layers erase. Applying those channels first leaves the third with its flat input, so the physical reduction is $I/504^9$. This uses disjoint leakage as in [the 420-level construction](../odd-ame/pack420.md).

The comparison **504 to 1** concerns density rank: independent uniform logical inputs on these same encodings have rank $7\cdot8\cdot9$, whereas the joint vector has rank one. It is not a state preparation speedup.

**56 and 72 levels.** For $s=7,8$ take the two adjacent layers of dimensions $s,s+1$ in the same placements. Use two vectors on $(i,i)$ and $(i,i+1)$ respectively, $0\le i<s$, with positive amplitudes of squared magnitudes $s-i$ and $i+1$. Sum their outer products and divide by $s(s+1)$. The supports are disjoint, each is a matching, and marginal numerators are $s+1$ and $s$. The same erasure argument gives two rank-two seeds.

## Shared phase constraints

For layers passing the uniform-input test, identify the additive label group $H=\prod_i\mathbb F_{q_i}^{m_i}$ with its dual using the trace pairings. Define

$$
 V(A)=\prod_i L_{i,A}\ker G_{i,T,A},\qquad B=\bigcup_{|A|=k} V(A).
$$

A classical mixture of product graph vectors can be chosen $k$-uniform with **rank at most $|B|$**. Indeed, by the cut calculation each surviving nonzero tuple of differences has a nonzero frequency in $V(A)$. It suffices to annihilate these frequencies. By Fourier inversion on $H/V(A)^\perp$, this asks for mass $1/|V(A)|$ on each coset of $V(A)^\perp$. The coset indicators span exactly the characters indexed by $V(A)$ over the complex numbers. Their combined rank is $|B|$ by orthogonality, including normalization. Rational rank agrees since the matrix is rational.

Start with uniform weights. For dependent occupied columns take a nonzero rational dependence $v$ on them. Its entries sum to zero. Subtract $\min_{v_i>0}(w_i/v_i)$ times $v$ from the weights. This preserves feasibility and deletes at least one branch. Stop at independent columns. The bound needs no numerical optimization or explicit list of the final weights.

## Parent coupling and coverage at 19

By [Pandya, 2612.00509v1, Theorem 1](https://arxiv.org/abs/2612.00509v1), a rank-$R$, $k$-uniform seed on $r$ levels suffices if there is an $\operatorname{AME}(n+1,Q)$ parent with $Q\ge R$. In fact, projecting the reference site onto distinct basis labels and multiplying by $\sqrt Q$ gives branches $v_i$ with

$$
 \mathrm{Tr}_T|v_i\rangle\langle v_j|=\delta_{ij} I/Q^k,
$$

since the reference together with $A$ is maximally mixed. Pair seed eigenvectors $u_i$ of weights $w_i$ with these branches in $\sum_i\sqrt{w_i}\,u_i\otimes v_i$. The reductions are $I/(rQ)^k$. For $Q=1$ a rank-one seed suffices. Parents multiply by tensor product.

**Parents.** For every prime power $q\ge n$, take the normalized equal superposition of evaluations of polynomials of degree at most $k$ at $n+1$ distinct extended field points. At infinity use the coefficient of degree $k$. Any $k+1$ evaluations determine the polynomial by root counting (if infinity occurs the difference has degree below $k$). Thus both sides of every balanced cut are bijective projections. These are the extended Reed-Solomon parents.

For $n=19$, the only further parent factors needed are $q=11,13,17$. The checker constructs them directly from [Hontarenko and Życzkowski, 2609.11796v2](https://arxiv.org/abs/2609.11796v2), (S30), (S31), (S50). In $\mathbb F_q[\theta]$ with $\theta^2=\alpha$, use these parameters (pairs denote $x+\theta z$):

| $q$ | $\alpha$ | $\tau$ | $b$ |
|---:|---:|---:|---:|
| 11 | 2 | (1,4) | (1,4) |
| 13 | 2 | (0,5) | (0,5) |
| 17 | 3 | (0,4) | (3,5) |

For the matrix $A$ of (S30)-(S31) check $A\bar A^T=-I$. In $(u,uA)$ constrain $u_x\in\theta\mathbb F_q$, $u_{-x}\in\mathbb F_q$ for $1\le x\le q-10$ and delete these systematic pairs. The 20 rows in $(X,Z)$ coordinates commute symplectically. Each ten-site restriction has rank 20, so no nonzero combination can be supported on ten or fewer sites.

**Stabilizer convention.** For a commuting label space use a basis over the prime field. With $X(a)|x\rangle=|x+a\rangle$ and $Z(b)|x\rangle=\chi(b\cdot x)|x\rangle$, use $X(a)Z(b)$ on basis generators in odd characteristic. In characteristic two use

$$
 i^{\mathrm{Tr}_{q/2}(a\cdot b)} X(a)Z(b)
$$

on **basis generators**, since the uncorrected square is $(-1)^{\mathrm{Tr}_{q/2}(a\cdot b)}I$. The corrected generators are involutions. Lift sums by products of the commuting generators. The group has one element per label and no nonidentity scalar. Its average is a Hermitian idempotent; only identity contributes to its trace. Here there are $q^{20}$ labels, so the projector has rank one. Tracing ten sites kills every nonidentity term, proving $\operatorname{AME}(20,q)$.

**Residuals.** In the maximal prime power factorization $d=rQ$, put powers of two at most 16 and odd prime powers at most 9 in $r$. Then $r\mid5040$ and all factors in $Q$ supply parents. For each of the 60 divisors, `joint.csv` gives the product of the individual ranks and the union size $|B|$ in the **original** site order. The empty product is a trivial seed of rank one. Start with $R(r)=|B|$, substitute the placed ranks 2, 2, 1 at 56, 72, 504, then minimize with $R(s)R(r/s)$ over proper splits in increasing order of $r$.

The maximum $rR(r)$ is $210\cdot64{,}430=13{,}530{,}300$. A gap must have $1\le Q<R(r)$ and $\gcd(r,Q)=1$. For $p=2,3,5,7$ dividing $Q$, require respectively $32,27,25,49$ to divide $Q$. These conditions give exactly the maximal-power splits missed by this test. Enumeration gives 61,552 gaps, the last $210\cdot64{,}429=13{,}530{,}090$. Above it the test succeeds, including at and beyond the maximum where $Q\ge R(r)$ automatically.

**Layer sources.** The binary layer uses [Pandya, 2611.17216v2, Appendix B, (B4)](https://arxiv.org/abs/2611.17216v2) with a free nineteenth site. The layers at $3,4,5,7,8$ use [Grassl's Code Tables](https://www.codetables.de/) at lengths $24,22,18,20,20$, respectively (quantum codes, table parameter $q^2$, dimension parameter 0). After conversion to graph form, omitted rows restricted to retained sites supply $L$; the five-level layer adds a mixed site instead. The nine-level layer uses a length-20 code over $\mathbb F_{81}$ with one site omitted. The graph tests use the displayed data directly, independently of any distance bound in a table.

## A constructive bound for every odd n

Let $n=2k+1\ge5$, $F(a)=\mathrm{lcm}(1,\ldots,a)$, $C_n=\binom nk$, $M=2F(k)$, and let $P$ run over the maximal prime powers in $M$, one per prime. Then $\operatorname{AME}(n,d)$ exists for every integer $d\ge D(n)$, where

$$
 D(n)=M+C_n\left(\prod_P(P+1)-M\right)\le k\,4^n.
$$

This uses [Hontarenko and Życzkowski, Theorem 1](https://arxiv.org/abs/2609.11796v2). With Reed-Solomon parents alone, take $M=F(2k)$ in the same formula; then $D(n)\le n\,8^n$.

Factor $d$ into whole maximal prime powers. Keep as residuals $q_i$ the odd ones at most $k$ and the binary one if at most $2k$. Their product $r$ divides $M$, since the largest power of two up to $2k$ is twice that up to $k$. Every remaining odd prime power has $2q\ge n+1$, so the cited theorem supplies the parent. Every remaining power of two has $q\ge n$. For the elementary variant keep all powers below $n$.

Take $L=I$ on each residual layer and choose the upper triangular edges independently and uniformly, reflecting across the diagonal. For a fixed cut, a nonzero difference on $A$ gives $n-k$ independent uniform crossing equations: each uses its own crossing edge with nonzero coefficient. Thus the mean kernel size is $1+(q^k-1)q^{k-n}\le 1+1/q$. By independence across layers and counting the common zero only once,

$$
 \mathbb E|B|\le1+C_n\left(\prod_i(1+1/q_i)-1\right).
$$

Some finite graph tuple attains at most this bound. The shared constraints therefore give $rR\le r+C_n(\prod_i(q_i+1)-r)\le D(n)$: the difference is the sum of proper subproducts and cannot decrease on enlarging or adding a factor. Thus $d\ge D(n)$ implies $Q=d/r\ge R$. Enumeration and rational elimination suffice; no efficient search bound is assumed.

Finally $F(a)\mid F(\lceil a/2\rceil)\binom a{\lfloor a/2\rfloor}$. Indeed a newly required $p^e$ has $p^{e-1}\le a/2$, and the $p^e$ term in the factorial valuation of the binomial contributes one missing factor of $p$. The middle coefficient is at most $4^{\lfloor a/2\rfloor}$ by the binomial sum (two equal maxima for odd $a$), hence $F(a)\le4^a$ by induction. For $P$ a power of $p$, $1+1/P\le p/(p-1)$. Bounding over all integers from 2 to $k$ telescopes to $k$. Thus

$$
 D(n)\le M C_n\prod_P(1+1/P)\le 2\cdot4^k\,2^n k=k\,4^n.
$$

For $M=F(2k)$ the corresponding estimate is $4^{2k}2^n(2k)\le n\,8^n$. At 19 the general bounds are 288,224,400 and 1,147,679,573,040 respectively. `check.py` checks finite arithmetic examples; the proof gives the unbounded statement.
