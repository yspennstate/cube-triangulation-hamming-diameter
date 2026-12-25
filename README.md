# Triangulating the cube with small Hamming diameter

Zenodo: [doi:10.5281/zenodo.24615665](https://doi.org/10.5281/zenodo.24615665) (all versions).

The paper: [main.pdf](paper/main.pdf)

These programs check the computations in the paper "Triangulating the cube with small Hamming diameter".
They need Python 3 with NumPy and SciPy (the exact checks use only the standard library).

| File | What it checks |
|---|---|
| `pal_check37.py` | Lemma 4.1: the liftings in dimensions three and seven, by a linear program on every face. |
| `pal_check11.py` | Proposition 4.2: the eleven-cube lifting, by a linear program on one face of each orbit. `python pal_check11.py full` runs every face. |
| `pal_check15.py` | Proposition 4.3: the fifteen-cube lifting rebuilt from the score lists in the certificate, by a linear program on each orbit. |
| `pal_exact.py` | Propositions 4.2 and 4.3 in exact rational arithmetic: Table 1 as printed in `paper/main.tex`, and the 35 witnesses in the certificate. |
| `pal_tab15.py` | Table 2 of the paper against the certificate. |
| `pal_table.py` | Table 3 and Corollaries 1.4 and 1.5 from the dimensions 1, 3, 7, 11, 15. |
| `cube15_certificate.json` | The fifteen-cube height (`scores`, `height`) and one witness measure for each face orbit (`faces`). |

Commands, run from this folder:

```
python pal_check37.py
python pal_check11.py
python pal_check15.py cube15_certificate.json
python pal_exact.py paper/main.tex cube15_certificate.json
python pal_tab15.py cube15_certificate.json paper/main.tex
python pal_table.py 15
```

Expected results: minimal gap 1 in dimensions three, seven and eleven; minimal gap 672 from the linear program in dimension fifteen
(in floating point), and exact minimal gaps 1 and 210 from `pal_exact.py`. `pal_check15.py` takes several minutes.

Encoding: a corner of the fifteen-cube is stored as a 15-bit integer whose bit t is the coordinate indexed by the
nonzero vector j = t+1 of F_2^4, with j_1 the lowest bit of j. In Table 1, bit j of a mask or a corner is the coordinate
j of Z/11.
