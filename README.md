# A strong energy inequality for free Dirac and vector fields of any mass

**Arhan Canli** (Quantavane). Preprint, 25 December 2026, version 2.0: `paper/main.tex`, `paper/main.pdf`. Not peer reviewed. Version 1.0 treated Dirac fields, and massive vector fields in flat space only; version 2.0 adds massive vector fields in curved spacetime (Section 5 and Appendix B). The added statements have the numbers P1 to P5, so the numbers of the older ones have not changed.

## The question
The strong energy condition says that gravity attracts: S = T_uu - T/2 >= 0 for every free observer u. Quantum fields violate it at single points. What about averages in time? In their review of energy conditions, **E.-A. Kontou and K. Sanders** ([arXiv:2003.01815](https://arxiv.org/abs/2003.01815), Table 3) list for which quantum fields an averaged inequality is known whose bound does not depend on the state. For the strong condition the entries for the Dirac field and for the Maxwell and Proca fields are question marks: "no such QEI has been derived yet but it is perhaps possible".

## What was known before
- **C. J. Fewster, R. Verch** ([math-ph/0105027](https://arxiv.org/abs/math-ph/0105027)): the energy density of the Dirac field, averaged along any timelike curve in curved spacetime, is bounded below in all Hadamard states. The idea that both products of the field with its adjoint are positive is used there.
- **C. J. Fewster, B. Mistry** ([gr-qc/0307098](https://arxiv.org/abs/gr-qc/0307098)): the explicit bound in flat space, with the constant 1/12π².
- **S. P. Dawson, C. J. Fewster** ([gr-qc/0604106](https://arxiv.org/abs/gr-qc/0604106)): an explicit bound in curved spacetime, relative to a reference state. **C. J. Smith** ([arXiv:0705.2203](https://arxiv.org/abs/0705.2203)): an absolute bound, without numbers.
- **C. J. Fewster, E.-A. Kontou** ([arXiv:1809.05047](https://arxiv.org/abs/1809.05047)): the strong energy condition of scalar fields. With a mass a term that depends on the state has to stay. **P. J. Brown, C. J. Fewster, E.-A. Kontou** ([arXiv:1803.11094](https://arxiv.org/abs/1803.11094)): the classical field with a mass.
- **C. J. Fewster, M. J. Pfenning** ([gr-qc/0303106](https://arxiv.org/abs/gr-qc/0303106)): the energy density of Maxwell and Proca fields, in curved spacetime for compact Cauchy surfaces with trivial first homology.
- **A. Belokogne, A. Folacci** ([arXiv:1512.06326](https://arxiv.org/abs/1512.06326)): the renormalised stress tensor of a massive vector field in curved spacetime. **C. J. Fewster, C. J. Smith** ([gr-qc/0702056](https://arxiv.org/abs/gr-qc/0702056)): inequalities without a reference state, for scalar fields.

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

For the Maxwell field the inequality follows from known work, and with explicit constants in curved spacetime from an [earlier preprint](https://github.com/arhancanli/quantavane-semiclassical-singularities) of ours.

## What is not shown
- Interacting fields are not treated.
- Massive vector fields in curved spacetime: explicit constants only for S and along short geodesics, not for the null energy. With a coupling of the field to the scalar curvature there is no such bound, not even in flat space.
- The null energy of the Dirac field: a preprint by S. Yeşilkaya ([doi:10.5281/zenodo.25064953](https://doi.org/10.5281/zenodo.25064953)) reports that it has no such lower bound. We did not check the proof, and our theorem does not contradict it.
- The constants are not the best ones. In flat space the smallest values that we found numerically, for one weight function, are about one third of the bound for mr ≤ 3. In curved spacetime the functions Δ and l are far from optimal.
- The search for earlier work did not include Zenodo itself, HAL, OSF, MathOverflow or theses. For massive vector fields it did not include hexagonmath.org and OpenAlex either. There is no statement of priority.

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

- `flat_fields.py`: the number 1.211, the bound and the lowest values over states on a momentum grid, the sums over polarisations.
- `curved_constants.py`: the constants of the theorem in curved spacetime with upward rounding, a second time with another method, and a test on R × S³.

- `vector_constants.py`: the constants of Theorem P2 with upward rounding; the proof uses them.
- `vector_second.py`: the same numbers with another method (same estimates, other arithmetic), and a test on R × S³.
- `vector_third.py`: the same numbers for r²K = 0.01, 0.02 and 0.04, from a second derivation of the estimates.
- `vector_desitter.py`: one formula of the proof against the exact two-point function in de Sitter space.
- `vector_states.py`: the inequality itself in squeezed states on R × S³.

All of them contain wrong statements as controls, which have to be rejected. The tests on R × S³ have margins of more than a factor of ten, and in none of the tests does the curvature vary.

## How it was made
AI tools were used for assistance in all parts of this work: finding and writing the proofs, the programs, the literature search, the internal checks and the text. The author takes responsibility for the content. Nobody outside the project has checked it.

## License
Text: CC BY 4.0 (`LICENSE`). Programs: MIT (`LICENSE-CODE`).
