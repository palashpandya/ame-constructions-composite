# Fifteen-party resources

The appendix verifier checks both text records on all 6435 retained seven-party subsets. For each subset it checks that restriction of the generator matrix to the complementary eight parties has full row rank. This excludes every nonidentity stabilizer supported inside the retained subset. Generator independence and symplectic commutation are checked first.

Each record begins with `STABILIZER N p b g`. Here `p` is prime, `b` is the number of prime-level systems per party and `g` is the number of independent generators. Both records have `N=15` and `b=1`. Each following row contains 30 digits, first the 15 X coordinates and then the 15 Z coordinates. Party indices run from 0 to 14.

For odd prime p set omega = exp(2 pi i/p), X|j> = |j+1> and Z|j> = omega^j |j>. Use D(x,z) = omega^((x dot z)/2) X^x Z^z, with division by two in F_p. Independent commuting rows specify their common +1 eigenspace. The normalized projector is rho = p^(-15) sum_{s in S} D(s). Its rank is p^(15-g).

`seed_15_5_rank5.txt` has 14 independent generators and rank five. It is an AME(14,5) state tensored with I_5/5 on party 14. Construct the parent using [Ball, Sec. 6](https://arxiv.org/abs/1907.04391), the k=7, q=5 case. Work over F_25 = F_5[e]/(e^2-e-3). Let A be the seven by seven circulant matrix with first row 2 times (e^10,e^10,1,e^6,e^3,e^6,1), and take G = [I_7 | A]. Convert each row of G and its e multiple from a+b e to symplectic coordinates X=a, Z=b. Append zero X and Z coordinates on party 14. The verifier checks the resulting seven-uniform density directly. Its product form does not prevent its use as a mixed seed in the coupling theorem.

`ame_15_7.txt` has 15 independent generators and rank one. Its matrix comes from [Code Tables, q=49, n=15, k=0](https://www.codetables.de/QECC/QECC.php?q=49&n=15&k=0). The all-cut check certifies this particular pure AME(15,7) state independently of the page's parameter label.

For the fifteen-party coverage argument the five-level factor multiplies both residual dimension and seed rank by five. The seven-level factor multiplies only the dimension. The sufficient integer bound is therefore 25 times 7 times 24 times 6144 = 25,804,800.
