# The minimum connective constant of an infinite cubic vertex-transitive graph

Zenodo: [10.5281/zenodo.25291267](https://doi.org/10.5281/zenodo.25291267)

Yitzchak Shmalo

Every infinite connected simple cubic vertex-transitive graph has connective
constant at least the golden mean (1+√5)/2. The doubly infinite ladder is the
only graph that attains it, and every other graph in the class has connective
constant greater than 184/113. This answers Question 1.1 of Grimmett and Li,
*Cubic graphs and the golden mean*, Discrete Math. 343 (2020).

## Files

- [`minimum_connective_constant_cubic_vt.pdf`](minimum_connective_constant_cubic_vt.pdf), `minimum_connective_constant_cubic_vt.tex`: the paper.
- `check_cover.py`: computes the row maxima of the comparison in Lemma 3
  (the program printed in the appendix).
- `check_cover_intervals.py`: proves the same inequalities on full intervals by
  a separate interpolation.
- `check_cover_sympy.py`: recomputes the row maxima with SymPy polynomials.
- `check_short_cycles.py`: the bound of Corollary 1 and the
  weighted crossings used for short cycles.
- `check_fixed_point.py`: the rational identities on the boundary of the
  conductance region.

All programs use exact rational arithmetic. All except `check_cover_sympy.py`
need only the Python 3 standard library; that one needs SymPy (tested with 1.14).

```
python3 check_cover.py
python3 check_cover_intervals.py
python3 check_cover_sympy.py
python3 check_short_cycles.py
python3 check_fixed_point.py
```
