# A weighted eight-uniform state at seventeen parties

The binary and ternary stabilizer supports come from the Six17 and Pair17 data with a new relative permutation. Use the actual rows in Pair128.txt. First line gives binary qubits per site b, counts h and g of binary and ternary stabilizers, then numbers k,l of appended logical operators. Rows come in order binary stabilizers, binary logical operators, ternary stabilizers, ternary logical operators. Each lists X before Z, grouped into b blocks of 17 for each binary half. Take Hermitian involution representatives and order-three representatives. The stabilizers are independent and commuting, so any consistent joint sector has dimensions 64 and 27. The appended operators centralize the stabilizers and are independent modulo them. A noncommuting Pauli or Weyl pair gives a qubit or qutrit matrix algebra (invert one generator if necessary), by diagonalizing the clock and transporting a basis by the shift. Other commuting generators label equal-dimensional joint eigenspaces by Pauli trace orthogonality.

## Pair128

Here b=2, h=28, g=14. All four binary operators commute and label sixteen sectors. The first two ternary operators label nine sectors, the last two act on a qutrit. Binary multiplicity is four, taken maximally mixed (I/4). There is no ternary multiplicity. On each occupied block use a rank-one qutrit projector with the weight below. Divide by 432.

* For columns j=0,1,2,3, put weight 16 at rows 3j,3j+1,3j+2 on an orthonormal qutrit basis.
* In column 4+j put weight 11 on each of the same three rows, and weight 15 on row 12+j.
* In column 8 put weight 12 on each of rows 12 through 15.

For each four-entry column with weights w, take a unit vector u with components sqrt(1−w_i/16). This exists because the weights sum to 48. Use as the four weighted vectors the projections of the four standard basis vectors onto u-perp, transported isometrically to the qutrit and multiplied by 4. Their squared norms are w_i, and the sum of outer products is 16 I. Before normalization each row has weight 27 and every column sums to 16 I, so both marginals are flat. There are 32 occupied blocks. Rank is 32·4=128.

## Physical verification

For every eight-site set, each list of stabilizers restricts independently to its complement. At least one of the binary and ternary lists stays independent there after appending the used logical directions. Since both logical marginals are flat, apart from the identity only terms nontrivial on both factors occur. Multiply each by arbitrary stabilizers. Independence on the complement in at least one factor kills every such term on tracing the complement. This proves eight-uniformity without any need to optimize amplitudes.

Compile frames.cpp with C++20 and assertions, read Pair128.txt on standard input. The counts are 24310 sets, with 2646 ternary and 46 binary leakage sets. This counts possible leakage of the entire specified linear space. The overlap vanishes.


