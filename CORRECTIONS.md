# Corrections

This file lists errors found while the papers were being written and how each was corrected. The first public versions already contain these corrections. Each entry says what an earlier draft claimed, what is true, and where the correct statement now appears. The numbers come from the working log and are kept so that entries can be traced.

To report a new error, please open an issue in this repository.

## Construction ("An elliptic Habiro ring for CM elliptic curves")

- **22.** An early draft said that, for the normalization c = 1, the quotient θ(αz)/θ(z)^{N(α)} is an elliptic function for every α tested. Only its constant term had been checked. When N(α) is even it is a section of a 2-torsion line bundle; only its square is elliptic. The theta-module results are stated for squares (§8).
- **25.** The proof that two systems of levels are cofinal bounded a sum of divisors E[α] incorrectly, because each E[k] occurs only once in D_n. The statement is true, and the proof now assigns distinct multiples of k to the copies of E[k].
- **26.** An early draft called the ring a Λ_{O_K}-ring in Borger's sense without qualification. Borger's notion depends on a base. What is proved is a Λ-structure over O_K with the bad primes inverted. Flatness of the limit, and the passage of the Frobenius congruences from the levels to the limit, are now proved.
- **27.** An early draft stated that every point of E over the algebraic closure of F_p is the reduction of a unique torsion point of order prime to p. This is false at split primes. The correct statement is Lemma 2.6(3), and the local structure theorem (Theorem 7.6) is proved by a different argument, using the closedness of ideals (Lemma 4.3).
- **28.** A Weierstrass-division step in the local analysis was unnecessary. Ideals of a complete noetherian local ring are closed, so the local factors are the completed local rings of the curve directly (Lemma 4.3).
- **29.** Lemma 10.1, on twists, claimed, citing Néron–Ogg–Shafarevich, that the Galois representation of E is unramified at a prime above p. This is false for its p-adic part. The proof now uses an ℓ-adic component with ℓ ≠ p.
- **30.** An identification of a completed tensor product with an uncompleted one was false, because K_p is not finite over K. The definitions in the section on coefficients were changed, and the proof of Theorem 9.3 was redone level by level.
- **31.** The theta module was called "rank one" without proof; the claim was removed. The completion of the ring was used before it was shown to be one; Propositions 4.2 and 7.5 now supply this (Mittag-Leffler).

## Ray Class ("Ray class algebras between Witt vectors and the Habiro ring")

- **32.** Draft versions presented as new or expected several results that Borger and de Smit already prove (*Explicit class field theory and the algebraic geometry of Λ-rings*, Proposition 11.9, Lemma 11.10, Proposition 11.11 and Theorem 11.12). The papers now attribute these results to them.
- **33.** A draft said that Habiro's ring adds or keeps jets that the limit of ray class algebras loses. This is false: Habiro's ring is a subring of that limit. What distinguishes it is an integral structure on jets.

## Jugendtraum ("CM torsion and ray class algebras")

- **32.** (as above) The local maximality theorem and the global theorem are due to Borger and de Smit, and are presented as such. The paper's new content is its framework and its answers on cotangent spaces.
- **34.** A draft claimed limiting cotangent dimensions 3 (for Q(i) at 1+i) and 2 (for Q(√−3) at √−3) "for large conductors". That claim rested on computations with small exponents only. It is now stated as a computation together with a conjecture.
- **38.** A draft conjectured a formula for the cotangent dimension for all local data with cyclic group. Computations found counterexamples over Z_2[ζ_8] and Z_3[ζ_9] (script `jt_conj_checks.py`). The formula is proved for all imaginary quadratic data, and the general conjecture was withdrawn.

## Regulator ("Frobenius lifts, regulators and Habiro modules")

- **37.** A draft said that the construction works for every integral input series. It does not: the input g = t admits no polar constant. The natural class of inputs is logarithms of unit power series, as in the work of Garoufalidis, Scholze, Wheeler and Zagier, and the conjecture at split primes is stated for that class. The valuation 2 of the polar constant is typical, not forced.
- **42.** Computations described as being at an inert prime used p = 11, which splits in Q(√−7). They were replaced by computations at p = 5 and p = 13, which are inert. Through degree 60 the congruences at p = 13 can be solved. The first degree in which they cannot is p² − p − 1, which is 155 for p = 13. The observation on inert primes now states this.

## Theta Chains ("Theta chains and elliptic Habiro rings")

- **23.** An early reading of the exponent 1/2 in the argument as a balance between two factorial terms was wrong. In the Lean source the lattice consists of target forms on unitary groups, and the exponent comes from the length of the chain.
- **24.** Certain couplings between variables were read as evidence of a genuinely multivariable theta function. For the small example frame they are one-variable terms written in other coordinates (script `stepanov_home_checks.py`). The paper's account of the couplings reflects this.
- **36.** Early descriptions of the Lean source as proving GRH for Hecke characters were wrong. It proves the Riemann hypothesis and GRH for Dirichlet L-functions, using an auxiliary imaginary quadratic field.
- **39.** A draft used "theta chain" for the frame products. In Alpöge's note, a theta chain is a chain of theta lifts. The title, abstract and introduction were corrected.
- **40.** A draft did not credit the Lean source for the analytic half of the proposition on pullbacks of frame products. It is now credited.
- **41.** A draft claimed, as plausible, that the source's frame products live on a translate of the cyclotomic subvariety. As stated, the claim was wrong; it was replaced by a proved description by semicharacters. The same draft also described the roles of the source's Theorems A and C in the main inequality backwards.
- **42.** (as above) The gluing discussion in §7 now uses p = 5 and p = 13.
