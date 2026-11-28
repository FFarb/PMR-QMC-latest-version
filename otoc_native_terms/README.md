# PMR-term OTOC V1

This is a deliberately narrow production-test implementation.  It measures

`F_ab(t)=< A^dagger(t) B^dagger A(t) B >_beta`

only when `A=D_a P_a` and `B=D_b P_b` are native Hamiltonian PMR terms.

The user supplies term indices, not Pauli strings:

```text
measure_otoc(H, term_a=0, term_b=2, beta=1.0,
            times=[0,.15,...,2.10], samples=10000, seed=1404)
```

The implementation uses the frozen ordinary PMRQMC sampler and the strict
single-root Eq.44/Eq.45 four-cut estimator in `src/otoc_term/pmr_term_otoc.hpp`. It does
not parse arbitrary Pauli operators, project sectors, construct `Q(t)` or
`Q_sec(t)`, call ED, or enumerate the Hilbert space.  `term_a` and `term_b`
are bounds-checked against the generated Hamiltonian term table and generated
XXZ terms are checked algebraically for Hermiticity.

The benchmark driver is `src/pmr_term_otoc_benchmark.cpp`; it evaluates every
ordered native-bond pair on one shared PMRQMC stream.  Independent ED and
plotting tools live under `validation_tools/` and are never included by the
production translation unit.

The PMRQMC core is copied unchanged from the validated core snapshot.  Build
the driver with the desired generated Hamiltonian header staged as
`src/pmrqmc/hamiltonian.hpp` and the normal PMRQMC compile-time parameters.
