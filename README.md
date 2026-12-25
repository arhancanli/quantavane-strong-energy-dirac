# A strong energy inequality for free Dirac and vector fields of any mass

**Arhan Canli** (Quantavane). Preprint, 26 December 2026, version 3.0: `paper/main.tex`, `paper/main.pdf`. Not peer reviewed. Version 1.0 treated Dirac fields, and massive vector fields in flat space only; version 2.0 added massive vector fields in curved spacetime (Section 5 and Appendix B, statements P1 to P5); version 3.0 adds the quantised Dirac field in external, classical electromagnetic fields (Section 6, statements X1 to X6). The numbers of the older statements and equations have not changed; the section "What is not shown" is now Section 7.

## The question
The strong energy condition says that gravity attracts: S = T_uu - T/2 >= 0 for every free observer u. Quantum fields violate it at single points. What about averages in time? In their review of energy conditions, **E.-A. Kontou and K. Sanders** ([arXiv:2003.01815](https://arxiv.org/abs/2003.01815), Table 3) list for which quantum fields an averaged inequality is known whose bound does not depend on the state. For the strong condition the entries for the Dirac field and for the Maxwell and Proca fields are question marks: "no such QEI has been derived yet but it is perhaps possible".

## What was known before
- **C. J. Fewster, R. Verch** ([math-ph/0105027](https://arxiv.org/abs/math-ph/0105027)): the energy density of the Dirac field, averaged along any timelike curve in curved spacetime, is bounded below in all Hadamard states. The idea that both products of the field with its adjoint are positive is used there.
- **C. J. Fewster, B. Mistry** ([gr-qc/0307098](https://arxiv.org/abs/gr-qc/0307098)): the explicit bound in flat space, with the constant 1/12π².
- **S. P. Dawson, C. J. Fewster** ([gr-qc/0604106](https://arxiv.org/abs/gr-qc/0604106)): an explicit bound in curved spacetime, relative to a reference state. **C. J. Smith** ([arXiv:0705.2203](https://arxiv.org/abs/0705.2203)): an absolute bound, without numbers.
- **C. J. Fewster, E.-A. Kontou** ([arXiv:1809.05047](https://arxiv.org/abs/1809.05047)): the strong energy condition of scalar fields. With a mass a term that depends on the state has to stay. **P. J. Brown, C. J. Fewster, E.-A. Kontou** ([arXiv:1803.11094](https://arxiv.org/abs/1803.11094)): the classical field with a mass.
- **C. J. Fewster, M. J. Pfenning** ([gr-qc/0303106](https://arxiv.org/abs/gr-qc/0303106)): the energy density of Maxwell and Proca fields, in curved spacetime for compact Cauchy surfaces with trivial first homology.
- **A. Belokogne, A. Folacci** ([arXiv:1512.06326](https://arxiv.org/abs/1512.06326)): the renormalised stress tensor of a massive vector field in curved spacetime. **C. J. Fewster, C. J. Smith** ([gr-qc/0702056](https://arxiv.org/abs/gr-qc/0702056)): inequalities without a reference state, for scalar fields.

- **J. Zahn** ([arXiv:1210.4031](https://arxiv.org/abs/1210.4031)): the Dirac field in general classical gauge fields and with a mass that is a function: existence of Hadamard states, the current, the stress tensor, and their freedom, which he interprets as a charge renormalisation. Before him **P. Marecki** ([hep-th/0312304](https://arxiv.org/abs/hep-th/0312304)) in flat space. **M. Wrochna** ([arXiv:1108.2982](https://arxiv.org/abs/1108.2982)): the ground state in static external potentials is a Hadamard state.
- For fields that interact there are results of another kind: **T. Hartman, S. Kundu, A. Tajdini** ([arXiv:1610.05308](https://arxiv.org/abs/1610.05308)) on the energy along complete light rays, and **A. Much, A. G. Passegger, R. Verch** ([arXiv:2210.01145](https://arxiv.org/abs/2210.01145)) on an approximate inequality in general quantum field theories, with a bound that depends on the state.

## The result
1. **Flat space.** For a free Dirac field of any mass, in every Hadamard state, along an inertial worldline, for real weight functions χ that vanish with their first derivative at the ends of an interval:

   ∫ χ² ⟨S⟩ ds ≥ − κ/(12π²) ∫ χ''² ds, with κ = 1 for mass zero and κ ≤ 1.211 for every mass.

   No term with ⟨ψ̄ψ⟩ is needed. The proof takes one page. The reason is Fermi statistics: the two products of a smeared field with its adjoint are both positive and add up to a number, so the contribution of each frequency is bounded from both sides. For mass zero the inequality follows from the known one for the energy density, because the trace of the stress tensor does not depend on the state. The content is the case of a mass.
2. **Every timelike curve, every globally hyperbolic spacetime:** a bound for the difference of two Hadamard states, without numbers. It is the proof of Fewster and Verch with one change.
3. **Curved spacetime, with explicit constants:** along timelike geodesics of length r that are short compared with the curvature radius, if seven derivatives of the curvature are bounded on the same scale. For mr ≥ 2 the bound does not depend on the mass m. For smaller mr it contains a small multiple of log(2/mr).
4. **Massive vector fields in flat space:** ∫ χ² ⟨S⟩ ds ≥ − 3/(16π²) ∫ χ''² ds for every mass, three times the constant of a scalar field.
5. **Massive vector fields along every timelike curve, in every globally hyperbolic spacetime** (Proposition P1): a bound for the difference of two Hadamard states, without numbers and without a condition on the topology.
6. **Massive vector fields in curved spacetime, with explicit constants** (Theorem P2), along timelike geodesics of length r, if the curvature and ten derivatives are bounded on a scale K^(-1/2) with r²K ≤ 0.06:

   ∫ χ² ⟨S⟩ ds ≥ − (3 + δ)/(16π²) ∫ χ''² ds, δ = Δ(r²K) + l(r²K) L + terms with the two free constants of the stress tensor, L = log(2/mr) for mr < 1 and L = 0 for mr ≥ 1.

   | r²K | 0.01 | 0.02 | 0.03 | 0.04 | 0.05 | 0.06 |
   |---|---|---|---|---|---|---|
   | Δ | 0.096 | 0.36 | 0.93 | 2.09 | 4.43 | 9.25 |
   | l | 0.0015 | 0.0099 | 0.035 | 0.091 | 0.198 | 0.383 |

   No negative power of the mass occurs, because the commutators of the field strength and of the field times its mass contain none.

7. **Dirac field in a given classical electromagnetic field** (Section 6). Only the Dirac field is quantised.
   - Along every timelike curve there is a bound relative to a reference state (Theorem X1). The method is the one of Fewster and Verch.
   - Along short geodesics the inequality of point 3 holds with the same constants, if K bounds the sum of the curvature and of √2 |eF|, and in the same way seven derivatives of both (Theorem X3). In flat space the part due to the field is of second order, with small constants (Theorem X4):

     | r²K | 0.01 | 0.02 | 0.04 | 0.06 | 0.1 | 0.2 | 0.3 | 0.5 |
     |---|---|---|---|---|---|---|---|---|
     | D_F, m > 0 | 0.00005 | 0.00021 | 0.00095 | 0.0024 | 0.0079 | 0.044 | 0.13 | 0.56 |
     | l_F | 0.000012 | 0.00005 | 0.00023 | 0.00056 | 0.0018 | 0.0093 | 0.026 | 0.093 |

   - The bound has to depend on the field: in every constant magnetic field the ground state has ⟨S⟩ < 0, if the charge is the one measured at large distances (Proposition X5). The one free constant is a renormalisation of the charge, and the logarithm in the bound is the known running of the charge.
   - A mass that depends on the position, if its gradient is parallel to the worldline (Proposition X6). This is mostly the known conformal covariance of the Dirac equation.

For the Maxwell field the inequality follows from known work, and with explicit constants in curved spacetime from an [earlier preprint](https://github.com/arhancanli/quantavane-semiclassical-singularities) of ours.

## What is not shown
- Interacting fields are not treated. In Section 6 the electromagnetic field is classical and given: no photons are exchanged or emitted, and the semiclassical Maxwell equation is not used.
- The external field has to be weak on the length r of the geodesic. A field of 5 microgauss, as in galaxies, is allowed up to r of about 0.24 mm, a field of 1 nanogauss up to about 17 mm. No conclusion about the expansion of the universe follows from Section 6: at the lengths needed there, fields as strong as in galaxies, and the microwave background if it is treated as a classical field, are not weak enough.
- Massive vector fields in curved spacetime: explicit constants only for S and along short geodesics, not for the null energy. With a coupling of the field to the scalar curvature there is no such bound, not even in flat space.
- The null energy of the Dirac field: a preprint by S. Yeşilkaya ([doi:10.5281/zenodo.25064953](https://doi.org/10.5281/zenodo.25064953)) reports that it has no such lower bound. We did not check the proof, and our theorem does not contradict it.
- The constants are not the best ones. In flat space the smallest values that we found numerically, for one weight function, are about one third of the bound for mr ≤ 3. In curved spacetime the functions Δ and l are far from optimal.
- The search for earlier work did not include Zenodo itself, HAL, OSF, MathOverflow or theses. For massive vector fields and for external fields it did not include hexagonmath.org and OpenAlex either. There is no statement of priority.

## Programs
Python 3 with NumPy, a few seconds each; `vector_desitter.py` needs mpmath, and the three programs `vector_constants.py`, `vector_third.py` and `vector_states.py` only the standard library:

    cd programs
    ./run_and_check.sh python3 flat_fields.py
    ./run_and_check.sh python3 curved_constants.py
    ./run_and_check.sh python3 vector_constants.py
    ./run_and_check.sh python3 vector_second.py
    ./run_and_check.sh python3 vector_third.py
    ./run_and_check.sh python3 vector_desitter.py
    ./run_and_check.sh python3 vector_states.py
    ./run_and_check.sh python3 external_constants.py
    ./run_and_check.sh python3 external_second.py

- `flat_fields.py`: the number 1.211, the bound and the lowest values over states on a momentum grid, the sums over polarisations.
- `curved_constants.py`: the constants of the theorem in curved spacetime with upward rounding, a second time with another method, and a test on R × S³.

- `vector_constants.py`: the constants of Theorem P2 with upward rounding; the proof uses them.
- `vector_second.py`: the same numbers with another method (same estimates, other arithmetic), and a test on R × S³.
- `vector_third.py`: the same numbers for r²K = 0.01, 0.02 and 0.04, from a second derivation of the estimates.
- `vector_desitter.py`: one formula of the proof against the exact two-point function in de Sitter space.
- `vector_states.py`: the inequality itself in squeezed states on R × S³.
- `external_constants.py`: the table of Theorem X4 with upward rounding; the proof uses these numbers. It reads the arithmetic from `curved_constants.py`.
- `external_second.py`: the same table with another method (same estimates, other arithmetic), an exact test with the Landau levels in a constant magnetic field, and the bounds in Propositions X5 and X6.

All of them contain wrong statements as controls, which have to be rejected. The tests on R × S³ have margins of more than a factor of ten, and in none of the tests does the curvature vary.

## How it was made
AI tools were used for assistance in all parts of this work: finding and writing the proofs, the programs, the literature search, the internal checks and the text. The author takes responsibility for the content. Nobody outside the project has checked it.

## License
Text: CC BY 4.0 (`LICENSE`). Programs: MIT (`LICENSE-CODE`).
