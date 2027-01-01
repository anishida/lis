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
* The meaning of the unknowns is not known. A node that belongs to one element, as at
  the corner of a mesh, has the pattern of the internal unknowns of that element and
  is eliminated with them, in one larger block. This is correct and adds no entry.
* Without internal unknowns such a node is a block of its own. With three unknowns per
  node, `min_size = 4` excludes these blocks, and also elements with three or fewer
  internal unknowns.
* To keep all nodes, set `max_size` to the number of internal unknowns per element.
  The elements at such corners then keep their internal unknowns as well.
* All equations with the same pattern are one candidate. One that is too large or would
  cause an entry is left out as a whole; no smaller part of it is tried. For an
  unsymmetric pattern the criterion is stricter than necessary.
* An isolated set, which would leave nothing to solve for, is not reported.
* A few stored or omitted zeros matter. If the application drops zero entries, the
  blocks can change between matrices; keep them for a series of equal patterns.
* Whether a block can be inverted is checked by the elimination, which returns
  `LIS_SC_SINGULAR_BLOCK`.

## Use

```c
LIS_INT nblocks = 0;
LIS_INT *block_ptr = malloc((A->n + 1) * sizeof(LIS_INT));
LIS_INT *block_dof = malloc(A->n * sizeof(LIS_INT));
lis_sc_lis_session *sc = NULL;
lis_sc_status st = LIS_SC_OUT_OF_MEMORY;

if (block_ptr && block_dof)
    st = lis_sc_lis_find_blocks(A, 4, 32, &nblocks, block_ptr, block_dof);
if (st == LIS_SC_OK && nblocks > 0)
    st = lis_sc_lis_create(A, nblocks, block_ptr, block_dof, 1e-13, &sc);
free(block_ptr);                      /* the session has its own copy */
free(block_dof);
if (st == LIS_SC_OK && sc) {
    /* lis_sc_lis_rhs, lis_solve with lis_sc_lis_matrix(sc), lis_sc_lis_reconstruct */
}
lis_sc_lis_destroy(sc);
```

Keep the two arrays if the session is updated later. `nblocks == 0` is a normal
result: solve `A` directly. As for the rest of the `lis_sc_lis_*` functions, complex
and MPI builds return `LIS_SC_UNSUPPORTED`.

For elastic solids and shells `lis_sc_solver_session_create_elastic` does all of this
and sets up smoothed-aggregation MFAMG, see doc/condensed-elasticity.md.

## Example

A shell model expanded to 8-node solids with nine incompatible-mode unknowns each:

| | unknowns | entries |
|---|---:|---:|
| assembled matrix | 152,416 | 8,399,424 |
| after elimination of the 10,208 blocks found | 60,544 | 3,226,080 |

The search took 0.09 s on one core. No entry was added.
