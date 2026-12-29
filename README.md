# The largest inradius of a simplex in the four-dimensional cube

Zenodo: [doi:10.5281/zenodo.24708123](https://doi.org/10.5281/zenodo.24708123) (all versions).

Yitzchak Shmalo, 29 November 2026.

The paper determines the largest radius of a Euclidean ball contained in a four-dimensional simplex that lies in the cube
[-1,1]^4. The answer is 3/(1+2 sqrt 7) = 0.47683..., and it is attained by exactly sixteen simplices: the simplex with
one vertex at a corner of the cube and the other four vertices at the four neighbours of the opposite corner, and its
images under the sign changes of the coordinates. Near-optimal simplices are close to one of these sixteen, with an
explicit linear stability bound. In every dimension n a simplex in [-1,1]^n has inradius at most 1/sqrt n, with
equality exactly when a Hadamard matrix of order n+1 exists.

## Contents

- `paper/main.tex`, [`paper/main.pdf`](paper/main.pdf) ([Zenodo version](https://doi.org/10.5281/zenodo.24708124)): the paper.
- `check_four_cube_counts.py`: enumerates the 4368 five-point subsets of {-1,1}^4, computes their determinants in exact
  integer arithmetic, and checks the counts of Lemma 3.1, the sixteen maximizers and the single-coordinate changes.
  Output: `four_cube_counts.txt`.
- `check_constants_exact.py`: checks the barycentric coordinates of the optimal simplex, the matrix H and every
  numerical inequality of Sections 3 to 5 in exact rational arithmetic. Output: `check_constants_exact.txt`.
- `check_cube_inradius_multistart.py`: the numerical search of Remark 6.3 (NumPy). Outputs: `multistart_n4_cap05.txt`
  (3000 starts, seed 1), `multistart_n4_cap001.txt` (40 starts, seed 7, step 0.01), `multistart_n3_cap05.txt`
  (n = 3, 500 starts, seed 2).

## Running the checks

    python3 check_four_cube_counts.py > four_cube_counts.txt
    python3 check_constants_exact.py > check_constants_exact.txt
    python3 check_cube_inradius_multistart.py 4 3000 1 0.5 > multistart_n4_cap05.txt
    python3 check_cube_inradius_multistart.py 4 40 7 0.01 20000 > multistart_n4_cap001.txt
    python3 check_cube_inradius_multistart.py 3 500 2 0.5 > multistart_n3_cap05.txt

The arguments of the search are the dimension, the number of starts, the seed, the largest step and the number of
iterations (default 3000). The first two scripts use only the Python standard library and finish in seconds. The
searches need NumPy and take longer; rerun with the arguments above, they reproduced `multistart_n4_cap001.txt` and
`multistart_n3_cap05.txt` exactly. `SHA256SUMS` lists the hashes of the files.
