# Six-level seeds of ranks 64 and 96

Each JSON file contains binary and ternary graph/label inputs, the two logical Weyl vectors, normalization and spectral data. A graph/label input over the prime field Fp defines orthonormal branches

`u_a(x) = p^(-N/2) exp(2 pi i (sum_{i<j} Gamma_ij x_i x_j + (a^T M) x)/p)`.

The physical embedding J maps a pair of binary and ternary logical labels to the tensor product of these branches, grouping the binary and ternary subsystems into six-level parties. The logical support has dimension K=144 at N=13 and K=216 at N=15.

Each logical vector is ordered as binary (eta, alpha), then ternary (eta, alpha). Its binary Weyl acts on label a by a shift alpha, multiplied by `i^(eta dot alpha mod 2) (-1)^(eta dot a)`. Its ternary Weyl shifts label b by alpha and multiplies by `omega^(-eta dot b)`, with omega the cubic root of unity. This fixes the phases as well as the Pauli classes.

For the two commuting order-six operators W_j, put `c=(2+omega)/3` and form

`rho = J [ K^(-1) product_j (I + c W_j + conjugate(c) W_j^dagger) ] J^dagger`.

The individual factors have eigenvalues 2,1,0,0,1,2. Equal multiplicities of the joint spectrum give positivity, trace one, ranks 64 and 96, and purities 25/1296 and 25/1944. The density acts on the original support. It is not a reduction of the physical Hilbert-space dimension.

`python3 code/paper/check_rank_reduced_seeds.py` reconstructs the physical normalizer errors supported on every required subset, checks the exact logical density over Q(i,omega), and verifies every detected Weyl expectation. It reads no stored success flags. It is the existing exact audit with repository-relative file loading and removal of checks unrelated to the paper's seed claim.
