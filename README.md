# Poseidon-31 CICO Analysis

Experimental Gröbner basis complexity of reduced-round Poseidon-31 over KoalaBear prime field.

## Overview

This repository contains the first experimental characterization of Gröbner basis complexity for Poseidon-31 (p = 2^31 - 2^24 + 1) using the Constrained Input Constrained Output (CICO) framework.

## Key Results

| Width (t) | RF | RP | CICO | Vars | Eqs | Time | dim | mult |
|-----------|----|----|------|------|-----|------|-----|------|
| 3 | 1 | 0 | 1 | 7 | 6 | 0.04s | 1 | 9 |
| 3 | 2 | 0 | 1 | 10 | 9 | 0.01s | 1 | 81 |
| 4 | 2 | 0 | 2 | 12 | 12 | 0.01s | 0 | 81 |
| 4 | 2 | 2 | 2 | 20 | 20 | 0.14s | 0 | 729 |
| 4 | 3 | 0 | 2 | 16 | 16 | 0.20s | 0 | 729 |
| 5 | 2 | 0 | 2 | 16 | 15 | 0.06s | 1 | 729 |
| 5 | 2 | 2 | 2 | 26 | 25 | TIMEOUT | - | - |
| 4 | 3 | 2 | 2 | 24 | 24 | TIMEOUT | - | - |

**Pattern discovered:** For zero-dimensional systems, `mult = 3^(2*RF)`

**Lower bound:** t=8, RF=2 — Singular 4.3.2 runs >5h, allocates >1.5GB RAM, exits halt 1

## Hardware & Software

- CPU: AMD Ryzen AI 7 350
- RAM: 32GB (23GB WSL)
- OS: Ubuntu 24.04 (WSL)
- Singular: 4.3.2
- Python: 3.12 with sympy
- msolve: 0.6.5 (incompatible with KoalaBear prime — segfault)

## Files

- `paper_poseidon_cico.tex` — IACR ePrint paper
- `poseidon_prize_v5.py` — Main experimental scaffold
- `sweep_results.csv` — Raw experimental data
- `poseidon_complexity.png` — Complexity curve plot
- `width8_final.sing` — Singular script for t=8 (tested >5h)
- `width8_5h_runtime.log` — Runtime log documenting lower bound

## Reproducibility

```bash
# Install dependencies
sudo apt install python3-sympy singular

# Run sweep
python3 poseidon_prize_v5.py --sweep

# Or test single configuration
python3 gen_width8_final.py
Singular -q width8_final.sing

Citation
If you use this work, please cite:

Lau90, "Concrete Gröbner Basis Complexity of Reduced-Round Poseidon-31 over KoalaBear",
IACR ePrint, 2026.

Contact
poseidon-research@proton.me
