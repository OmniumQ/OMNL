# OMNL — Omnium Master Number Line

**An upper-level research extension of ONL (Omnium Number Line)**  
Researcher: Niyazi ÖCAL · [ORCID 0009-0003-6379-1479](https://orcid.org/0009-0003-6379-1479)  
Research record: **8 December 2026** · Candidate research model

[English](README.md) · [Türkçe](README_TR.md)

![OMNL number line](figures/omnl_number_line.svg)

$$\longleftarrow\cdots\;-2^{-}\quad-1^{-}\quad-0^{-}\quad\Omega_0\quad+0^{+}\quad+1^{+}\quad+2^{+}\;\cdots\longrightarrow$$

OMNL retains ONL's single Source Number reference $\Omega_0$, directed internal states, and existing computational mechanisms. It extends the ordinary and ONL number-line representations with directed states for the numbers and top-down computational priority with bidirectional feedback. The three labelled zero states in the notation are not three independent physical source centres. No new universal arithmetic or physical law is claimed.

## Research record

| Revision | Main result | Original files |
|---|---|---|
| OMNL R01 | 144 solutions / 28,080 steps; top-down 5.058 s vs bottom-up 5.136 s; near-identical fine solutions | [R01](experiments/OMNL_R01/) |
| Classical / quantum-state simulation / OMNL | 24 scenarios; classical, refined quantum-state simulation and OMNL meet reference error target | [Comparison](experiments/OMNL_UCM_KARSILASTIRMA/) |
| Experiment 3 R01 | Exact parity counting for SAT; 44 archive inputs plus stress tests | [R01](experiments/OMNL_DENEY3_R01/) |
| Experiment 3 R02 | Exponential worst-case prefix for the R01 counting algorithm | [R02](experiments/OMNL_DENEY3_R02/) |
| Experiment 1 R01 | Finite two-oscillator FLRW example; exact symmetry reduction | [R01](experiments/OMNL_DENEY1_R01/) |
| Experiment 1 R02 | Moving Fock basis, adaptive dimensions and conditional error bound | [R02](experiments/OMNL_DENEY1_R02/) |

Experiments 1 and 3 were briefly reopened on 8 December and subsequently **closed**. Neither P vs NP nor a general GR–QFT unification was solved. CPU quantum-state simulation is not a QPU benchmark. No universal hierarchy reduction or hardware speedup is proved.

## Repository guide

- [Mathematical record and results (TR)](docs/ARASTIRMA_TR.md)
- [Research record (EN)](docs/RESEARCH_EN.md)
- [Discussion and decisions (TR)](docs/KONUSMA_VE_KARARLAR_TR.txt)
- [Related shared UCM record](docs/SHARED_UCM_EN.md) · [equations (TR)](docs/ORTAK_UCM_TR.md)
- [Reproduction notes](REPRODUCE.md) · [source inventory](SOURCE_MANIFEST.csv) · [checksums](SHA256SUMS.txt)

The `experiments/` directory contains original research code and raw CSV/JSON/log files; `related_ucm/` contains only the two later shared UCM studies directly relevant to OMNL/OONL. Documentation and the approved number-line redraw are separately identified. The original code is preserved unchanged. No calculations were rerun for this release.

See [NOTICE.md](NOTICE.md). A public reuse licence has not been selected.
