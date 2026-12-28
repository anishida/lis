# Finding element-internal unknowns for static condensation

`lis_sc_*` eliminates small independent blocks of unknowns before the solve and
recovers them afterwards. The caller had to know the blocks. `lis_sc_lis_find_blocks`
(and `lis_sc_find_blocks` for plain CSR arrays) finds them in the matrix, so that no
element information is needed. Nothing calls it by default.

Typical cases are incompatible modes, bubble functions, and a discontinuous pressure
that has its own diagonal entries. A pressure block without them is not found.

## Criterion

A block is a set of equations with the same column pattern such that every other
equation that refers to the set contains that whole pattern. Eliminating it adds no
entry to the remaining matrix. Only the pattern is used, not the values.

* Blocks have `min_size` to `max_size` unknowns and are not coupled to each other.
* The nodal unknowns of a node that belongs to one element satisfy the criterion as
  well. With three unknowns per node, `min_size = 4` leaves these nodes alone. It also
  leaves alone elements with three or fewer internal unknowns.
* An isolated set, which would leave nothing to solve for, is not reported.
* A few stored or omitted zeros matter. If the application drops zero entries, the
  blocks can change between matrices; keep them for a series of equal patterns.
* Whether a block can be inverted is checked by the elimination, which returns
  `LIS_SC_SINGULAR_BLOCK`.

## Use

```c
LIS_INT nblocks, *block_ptr, *block_dof;      /* n+1 and n entries */
lis_sc_lis_session *sc = NULL;

st = lis_sc_lis_find_blocks(A, 4, 32, &nblocks, block_ptr, block_dof);
if (st == LIS_SC_OK && nblocks > 0)
    st = lis_sc_lis_create(A, nblocks, block_ptr, block_dof, 1e-13, &sc);
/* lis_sc_lis_rhs, lis_solve with lis_sc_lis_matrix(sc), lis_sc_lis_reconstruct */
```

`nblocks == 0` is a normal result: solve `A` directly. As for the rest of the
`lis_sc_lis_*` functions, complex and MPI builds return `LIS_SC_UNSUPPORTED`.

## Example

A shell model expanded to 8-node solids with nine incompatible-mode unknowns each:

| | unknowns | entries |
|---|---:|---:|
| assembled matrix | 152,416 | 8,399,424 |
| after elimination of the 10,208 blocks found | 60,544 | 3,226,080 |

The search took 0.09 s and the elimination 1.6 s, each on one core. No entry was added.
