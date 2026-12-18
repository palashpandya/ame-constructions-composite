# A rank-six state at twelve levels for fifteen parties

Six12.txt uses the format of joint.md with n=15, b=2, h=28, g=13, t=2. The binary logical system has dimension four. The ternary code has two logical qutrits. Choose the active qutrit from the displayed Weyl pair, rescaling the second vector if needed. In ququart–qutrit order, mix the projectors onto the following two orthonormal vectors with equal weights.

    (√3 |00⟩ + √2 |11⟩ + |22⟩)/√6
    (|10⟩ + √2 |21⟩ + √3 |32⟩)/√6

Each ququart index has total probability 1/4 and each qutrit index has probability 1/3. Neither marginal has off-diagonal entries because within each vector both lists of indices have no repetitions. Put normalized identity on the other qutrit, giving rank 2·3=6. With t=2 in the construction of joint.md this is K/6=36/6 in fullcheck.cpp.

Compile fullcheck.cpp with C++20 and assertions enabled, and run it with argument 2, reading Six12.txt from standard input. All 6,435 seven-sets have independent base restrictions on their complements. The binary extension can lose independence on 270 sets and the ternary extension on 636, with empty intersection. As in joint.md this kills all correlations between the two active systems. This is a rank upper bound.

The 11-level parent gives AME(15,132). The first 28 binary stabilizers define the four-level projector. They are independent on thirty qubits, giving rank 2^(30−28)=4. Independence on every eight-site complement makes its normalized projector seven-uniform.
