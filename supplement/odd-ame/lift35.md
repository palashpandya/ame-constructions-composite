# Extending the 35-level construction

Use the notation of translate35.md. Call a seven-set red if the quinary logical extension loses independence on its complement. For any j≠k the cross reduction of e_j⊗W^j g and e_k⊗W^k g is zero on every seven-set, by exactly the proof there. Away from the 192 red sets each individual diagonal is maximally mixed. On a red set the average diagonal is maximally mixed.

Suppose an additional factor has a state ρ of rank s on fifteen sites, with an active logical system A of dimension a ≤ 5. More precisely, start with the product ρ⊗I_A/a and apply a fixed isometry to the additional physical systems. Assume its image is seven-uniform. On each red set assume the reduction remains flat when I_A/a is replaced by any density on A. Then the following construction has rank s. In the 35-level superposition append to branch j the unit vector

    u_j = (1/√a) Σ_{k=0}^{a−1} exp(2πijk/5) |k⟩.

Tensor the resulting pure state with ρ and apply the isometry. The cross terms still vanish. Off red sets we can average the appended states since all 35-level diagonal reductions coincide, and the five projectors average to I_A/a. On red sets the added reductions coincide by assumption, so we can average the 35-level diagonals instead. This proves seven-uniformity without any requirement on cross terms of the extra factor.

Run link35.py to verify that the quinary rows coincide with Twenty.txt. Reorder the sites of both codes by perm35.txt, using zero-based positions. At site k of Pure35 use site p[k] of Twenty. In both files the quinary rows are the last sixteen rows. The companion check in run.sh certifies the following fact.

* Twenty.txt. Take the whole four-dimensional logical space as A, invisible on red sets by five.cpp mode 2. With no remaining multiplicity the rank is one. This proves AME(15,140).

Each assertion of invisibility includes multiplication by the stabilizer projector. The ranks are exact for the displayed states, with no minimality claim.

