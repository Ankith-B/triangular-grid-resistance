# Supplementary code: "The Resistance Between Two Corners of a Triangular Grid"

Requires Python 3 with numpy, scipy, mpmath and pyamg:

    pip install numpy scipy mpmath pyamg

Run each script with `python3 <script>.py` from this folder.

| Script | What it computes |
|---|---|
| `grid.py` | Library: sparse Kirchhoff solver for r_n (T_n) and r'_n (T'_n, `half=True`) |
| `exact.py` | Exact rational values r_1 to r_8 (Section 1) |
| `cross.py` | r_n - H_n at n = 150, 500, 700, 723 to 726, 800 (Section 6) |
| `mono.py` | r_n - H_n for every n <= 800: increasing for n >= 4, first positive at n = 725 (Section 6; about 30 minutes) |
| `big.py` | r_n for n = 2048 and 3072 by algebraic multigrid (Table 1) |
| `fit.py` | The least-squares fits for b, c, c_1 (Section 6) |
| `thm3.py` | Formula (3) against a direct solve; the constant c'; Lemma 13 and Remark 14; equation (10) |
| `remark17.py` | Formula (3) in 80-bit precision for m = 32 to 512 and Richardson extrapolation (Remark 17) |
| `ewald.py` | Ewald summation check of the constants in Lemma 16 to 25 digits |
| `hendel.py` | Delta-Y reduction: exact t_1(6,1) and r_6, x_n - sqrt(3)/pi, t_1(150,1) (Section 6) |
| `hendel_mp.py` | The same reduction in 30-digit arithmetic for n = 80 and 160 (Section 6) |
