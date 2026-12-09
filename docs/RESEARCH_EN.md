# OMNL — research record, 8 December 2026

OMNL is a higher-level ONL research model, with a single shared source and directed internal number states. Top-down scheduling takes priority while bidirectional feedback remains. The seven numerical states are not seven geometrical source centres. Exact reduction to a single internal representation is available in some symmetric examples, not universally.

The archived R01 benchmark uses the original R05 dynamics and changes edge-update order only. It has 144 solutions (28,080 steps), with 5.05765 s top-down, 5.13567 s bottom-up, 5.16090 s original SORT. The maximum top/bottom fine-state difference is 9.2736254e-12. This is a single timing benchmark, not statistical speedup evidence.

The 24-case comparative benchmark uses DOP853, CPU state-vector simulation with four-qubit encoding, and OMNL closed-loop adaptive propagation. The reference discrepancies after refinement are at most 7.898118e-8, 9.309526e-6 and 5.537199e-6, respectively. The symmetric invariant subspace reduces 14 coefficients to 2; any equivalent classical algorithm may use that symmetry.

Experiment 3 R01 represents even/odd satisfying counts as a+bE, E²=1. Exact conditioning, independent-component products, and free-variable factors preserve counts; this is a DPLL-like algorithm. R02 establishes an exponential prefix for this particular full counting implementation with n=9k and m=12k. It does not settle P vs NP. Experiment 3 was closed again.

Experiment 1 R01 uses a three-state orthogonal Q/C transformation and a finite two-oscillator FLRW model. Parity sectors yield a 75% exact reduction for a single occupied sector. R02 uses a moving Fock basis, adaptive expansion, rank selection and a conditional energy-norm error inequality. The noninteracting Gaussian tail bound is analytic; the interacting infinite-dimensional Galerkin convergence and certified integral error remain open. No general GR–QFT unification was established. Experiment 1 was closed again.

The exact equations and detailed qualifications are in [ARASTIRMA_TR.md](ARASTIRMA_TR.md) and the six original experiment READMEs. The later [shared UCM studies](SHARED_UCM_EN.md) are preserved without claiming a new experiment. No hardware quantum test was performed.
