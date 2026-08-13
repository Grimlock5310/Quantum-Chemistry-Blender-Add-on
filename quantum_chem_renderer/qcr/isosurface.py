"""Vectorised marching cubes for scalar fields on arbitrary lattices.

Design notes
------------
* The classic Lorensen/Cline triangle table is used (the widely republished
  "Polygonising a scalar field" tables).  Only ``TRI_TABLE`` is stored; the
  edge table is redundant and is derived from it, which removes a whole class
  of table-transcription bugs.
* Extraction happens in **index space** and the resulting vertices are mapped
  through the grid's axis vectors afterwards.  Non-orthogonal and rotated
  grids therefore work exactly, with no special casing.
* Vertices are deduplicated by a canonical *edge key*, so the output is a
  watertight indexed mesh: every interior edge is shared by exactly two
  triangles.  ``check_watertight`` asserts this and the test suite enforces it.
* Everything is numpy; no SciPy, no scikit-image, no compiled extension.  This
  is what keeps the add-on dependency-free inside Blender's bundled Python.

Sign convention
---------------
``extract_isosurface(grid, level)`` returns the boundary of the region where
the field is **greater than** ``level``, with triangle winding such that face
normals point **out of** that region (toward lower values).  For orbital
phases, call it once at ``+iso`` and once at ``-iso`` with ``negative=True``,
which extracts the boundary of ``field < -iso`` with correctly outward
normals.
"""

from __future__ import annotations

from typing import Dict, List, Optional, Tuple

import numpy as np

from .cube import Grid

# ---------------------------------------------------------------------------
# Tables
# ---------------------------------------------------------------------------
# Corner ordering (Lorensen):
#   0 (0,0,0)  1 (1,0,0)  2 (1,1,0)  3 (0,1,0)
#   4 (0,0,1)  5 (1,0,1)  6 (1,1,1)  7 (0,1,1)
_CORNERS = np.array([
    [0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0],
    [0, 0, 1], [1, 0, 1], [1, 1, 1], [0, 1, 1],
], dtype=np.int64)

# Edge e connects corner pair _EDGE_CORNERS[e].
_EDGE_CORNERS = np.array([
    [0, 1], [1, 2], [2, 3], [3, 0],
    [4, 5], [5, 6], [6, 7], [7, 4],
    [0, 4], [1, 5], [2, 6], [3, 7],
], dtype=np.int64)

# Canonical identity of each edge: the lattice node it starts from (relative to
# the cell's base index) and the axis it runs along.  Two neighbouring cells
# that share an edge produce the same key, which is what makes the mesh
# watertight.
_EDGE_ANCHOR = np.array([
    [0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 0],
    [0, 0, 1], [1, 0, 1], [0, 1, 1], [0, 0, 1],
    [0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0],
], dtype=np.int64)
_EDGE_AXIS = np.array([0, 1, 0, 1, 0, 1, 0, 1, 2, 2, 2, 2], dtype=np.int64)

_TRI_TABLE_TEXT = """
-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1
0,8,3,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1
0,1,9,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1
1,8,3,9,8,1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1
1,2,10,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1
0,8,3,1,2,10,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1
9,2,10,0,2,9,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1
2,8,3,2,10,8,10,9,8,-1,-1,-1,-1,-1,-1,-1
3,11,2,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1
0,11,2,8,11,0,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1
1,9,0,2,3,11,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1
1,11,2,1,9,11,9,8,11,-1,-1,-1,-1,-1,-1,-1
3,10,1,11,10,3,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1
0,10,1,0,8,10,8,11,10,-1,-1,-1,-1,-1,-1,-1
3,9,0,3,11,9,11,10,9,-1,-1,-1,-1,-1,-1,-1
9,8,10,10,8,11,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1
4,7,8,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1
4,3,0,7,3,4,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1
0,1,9,8,4,7,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1
4,1,9,4,7,1,7,3,1,-1,-1,-1,-1,-1,-1,-1
1,2,10,8,4,7,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1
3,4,7,3,0,4,1,2,10,-1,-1,-1,-1,-1,-1,-1
9,2,10,9,0,2,8,4,7,-1,-1,-1,-1,-1,-1,-1
2,10,9,2,9,7,2,7,3,7,9,4,-1,-1,-1,-1
8,4,7,3,11,2,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1
11,4,7,11,2,4,2,0,4,-1,-1,-1,-1,-1,-1,-1
9,0,1,8,4,7,2,3,11,-1,-1,-1,-1,-1,-1,-1
4,7,11,9,4,11,9,11,2,9,2,1,-1,-1,-1,-1
3,10,1,3,11,10,7,8,4,-1,-1,-1,-1,-1,-1,-1
1,11,10,1,4,11,1,0,4,7,11,4,-1,-1,-1,-1
4,7,8,9,0,11,9,11,10,11,0,3,-1,-1,-1,-1
4,7,11,4,11,9,9,11,10,-1,-1,-1,-1,-1,-1,-1
9,5,4,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1
9,5,4,0,8,3,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1
0,5,4,1,5,0,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1
8,5,4,8,3,5,3,1,5,-1,-1,-1,-1,-1,-1,-1
1,2,10,9,5,4,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1
3,0,8,1,2,10,4,9,5,-1,-1,-1,-1,-1,-1,-1
5,2,10,5,4,2,4,0,2,-1,-1,-1,-1,-1,-1,-1
2,10,5,3,2,5,3,5,4,3,4,8,-1,-1,-1,-1
9,5,4,2,3,11,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1
0,11,2,0,8,11,4,9,5,-1,-1,-1,-1,-1,-1,-1
0,5,4,0,1,5,2,3,11,-1,-1,-1,-1,-1,-1,-1
2,1,5,2,5,8,2,8,11,4,8,5,-1,-1,-1,-1
10,3,11,10,1,3,9,5,4,-1,-1,-1,-1,-1,-1,-1
4,9,5,0,8,1,8,10,1,8,11,10,-1,-1,-1,-1
5,4,0,5,0,11,5,11,10,11,0,3,-1,-1,-1,-1
5,4,8,5,8,10,10,8,11,-1,-1,-1,-1,-1,-1,-1
9,7,8,5,7,9,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1
9,3,0,9,5,3,5,7,3,-1,-1,-1,-1,-1,-1,-1
0,7,8,0,1,7,1,5,7,-1,-1,-1,-1,-1,-1,-1
1,5,3,3,5,7,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1
9,7,8,9,5,7,10,1,2,-1,-1,-1,-1,-1,-1,-1
10,1,2,9,5,0,5,3,0,5,7,3,-1,-1,-1,-1
8,0,2,8,2,5,8,5,7,10,5,2,-1,-1,-1,-1
2,10,5,2,5,3,3,5,7,-1,-1,-1,-1,-1,-1,-1
7,9,5,7,8,9,3,11,2,-1,-1,-1,-1,-1,-1,-1
9,5,7,9,7,2,9,2,0,2,7,11,-1,-1,-1,-1
2,3,11,0,1,8,1,7,8,1,5,7,-1,-1,-1,-1
11,2,1,11,1,7,7,1,5,-1,-1,-1,-1,-1,-1,-1
9,5,8,8,5,7,10,1,3,10,3,11,-1,-1,-1,-1
5,7,0,5,0,9,7,11,0,1,0,10,11,10,0,-1
11,10,0,11,0,3,10,5,0,8,0,7,5,7,0,-1
11,10,5,7,11,5,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1
10,6,5,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1
0,8,3,5,10,6,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1
9,0,1,5,10,6,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1
1,8,3,1,9,8,5,10,6,-1,-1,-1,-1,-1,-1,-1
1,6,5,2,6,1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1
1,6,5,1,2,6,3,0,8,-1,-1,-1,-1,-1,-1,-1
9,6,5,9,0,6,0,2,6,-1,-1,-1,-1,-1,-1,-1
5,9,8,5,8,2,5,2,6,3,2,8,-1,-1,-1,-1
2,3,11,10,6,5,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1
11,0,8,11,2,0,10,6,5,-1,-1,-1,-1,-1,-1,-1
0,1,9,2,3,11,5,10,6,-1,-1,-1,-1,-1,-1,-1
5,10,6,1,9,2,9,11,2,9,8,11,-1,-1,-1,-1
6,3,11,6,5,3,5,1,3,-1,-1,-1,-1,-1,-1,-1
0,8,11,0,11,5,0,5,1,5,11,6,-1,-1,-1,-1
3,11,6,0,3,6,0,6,5,0,5,9,-1,-1,-1,-1
6,5,9,6,9,11,11,9,8,-1,-1,-1,-1,-1,-1,-1
5,10,6,4,7,8,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1
4,3,0,4,7,3,6,5,10,-1,-1,-1,-1,-1,-1,-1
1,9,0,5,10,6,8,4,7,-1,-1,-1,-1,-1,-1,-1
10,6,5,1,9,7,1,7,3,7,9,4,-1,-1,-1,-1
6,1,2,6,5,1,4,7,8,-1,-1,-1,-1,-1,-1,-1
1,2,5,5,2,6,3,0,4,3,4,7,-1,-1,-1,-1
8,4,7,9,0,5,0,6,5,0,2,6,-1,-1,-1,-1
7,3,9,7,9,4,3,2,9,5,9,6,2,6,9,-1
3,11,2,7,8,4,10,6,5,-1,-1,-1,-1,-1,-1,-1
5,10,6,4,7,2,4,2,0,2,7,11,-1,-1,-1,-1
0,1,9,4,7,8,2,3,11,5,10,6,-1,-1,-1,-1
9,2,1,9,11,2,9,4,11,7,11,4,5,10,6,-1
8,4,7,3,11,5,3,5,1,5,11,6,-1,-1,-1,-1
5,1,11,5,11,6,1,0,11,7,11,4,0,4,11,-1
0,5,9,0,6,5,0,3,6,11,6,3,8,4,7,-1
6,5,9,6,9,11,4,7,9,7,11,9,-1,-1,-1,-1
10,4,9,6,4,10,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1
4,10,6,4,9,10,0,8,3,-1,-1,-1,-1,-1,-1,-1
10,0,1,10,6,0,6,4,0,-1,-1,-1,-1,-1,-1,-1
8,3,1,8,1,6,8,6,4,6,1,10,-1,-1,-1,-1
1,4,9,1,2,4,2,6,4,-1,-1,-1,-1,-1,-1,-1
3,0,8,1,2,9,2,4,9,2,6,4,-1,-1,-1,-1
0,2,4,4,2,6,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1
8,3,2,8,2,4,4,2,6,-1,-1,-1,-1,-1,-1,-1
10,4,9,10,6,4,11,2,3,-1,-1,-1,-1,-1,-1,-1
0,8,2,2,8,11,4,9,10,4,10,6,-1,-1,-1,-1
3,11,2,0,1,6,0,6,4,6,1,10,-1,-1,-1,-1
6,4,1,6,1,10,4,8,1,2,1,11,8,11,1,-1
9,6,4,9,3,6,9,1,3,11,6,3,-1,-1,-1,-1
8,11,1,8,1,0,11,6,1,9,1,4,6,4,1,-1
3,11,6,3,6,0,0,6,4,-1,-1,-1,-1,-1,-1,-1
6,4,8,11,6,8,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1
7,10,6,7,8,10,8,9,10,-1,-1,-1,-1,-1,-1,-1
0,7,3,0,10,7,0,9,10,6,7,10,-1,-1,-1,-1
10,6,7,1,10,7,1,7,8,1,8,0,-1,-1,-1,-1
10,6,7,10,7,1,1,7,3,-1,-1,-1,-1,-1,-1,-1
1,2,6,1,6,8,1,8,9,8,6,7,-1,-1,-1,-1
2,6,9,2,9,1,6,7,9,0,9,3,7,3,9,-1
7,8,0,7,0,6,6,0,2,-1,-1,-1,-1,-1,-1,-1
7,3,2,6,7,2,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1
2,3,11,10,6,8,10,8,9,8,6,7,-1,-1,-1,-1
2,0,7,2,7,11,0,9,7,6,7,10,9,10,7,-1
1,8,0,1,7,8,1,10,7,6,7,10,2,3,11,-1
11,2,1,11,1,7,10,6,1,6,7,1,-1,-1,-1,-1
8,9,6,8,6,7,9,1,6,11,6,3,1,3,6,-1
0,9,1,11,6,7,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1
7,8,0,7,0,6,3,11,0,11,6,0,-1,-1,-1,-1
7,11,6,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1
7,6,11,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1
3,0,8,11,7,6,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1
0,1,9,11,7,6,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1
8,1,9,8,3,1,11,7,6,-1,-1,-1,-1,-1,-1,-1
10,1,2,6,11,7,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1
1,2,10,3,0,8,6,11,7,-1,-1,-1,-1,-1,-1,-1
2,9,0,2,10,9,6,11,7,-1,-1,-1,-1,-1,-1,-1
6,11,7,2,10,3,10,8,3,10,9,8,-1,-1,-1,-1
7,2,3,6,2,7,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1
7,0,8,7,6,0,6,2,0,-1,-1,-1,-1,-1,-1,-1
2,7,6,2,3,7,0,1,9,-1,-1,-1,-1,-1,-1,-1
1,6,2,1,8,6,1,9,8,8,7,6,-1,-1,-1,-1
10,7,6,10,1,7,1,3,7,-1,-1,-1,-1,-1,-1,-1
10,7,6,1,7,10,1,8,7,1,0,8,-1,-1,-1,-1
0,3,7,0,7,10,0,10,9,6,10,7,-1,-1,-1,-1
7,6,10,7,10,8,8,10,9,-1,-1,-1,-1,-1,-1,-1
6,8,4,11,8,6,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1
3,6,11,3,0,6,0,4,6,-1,-1,-1,-1,-1,-1,-1
8,6,11,8,4,6,9,0,1,-1,-1,-1,-1,-1,-1,-1
9,4,6,9,6,3,9,3,1,11,3,6,-1,-1,-1,-1
6,8,4,6,11,8,2,10,1,-1,-1,-1,-1,-1,-1,-1
1,2,10,3,0,11,0,6,11,0,4,6,-1,-1,-1,-1
4,11,8,4,6,11,0,2,9,2,10,9,-1,-1,-1,-1
10,9,3,10,3,2,9,4,3,11,3,6,4,6,3,-1
8,2,3,8,4,2,4,6,2,-1,-1,-1,-1,-1,-1,-1
0,4,2,4,6,2,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1
1,9,0,2,3,4,2,4,6,4,3,8,-1,-1,-1,-1
1,9,4,1,4,2,2,4,6,-1,-1,-1,-1,-1,-1,-1
8,1,3,8,6,1,8,4,6,6,10,1,-1,-1,-1,-1
10,1,0,10,0,6,6,0,4,-1,-1,-1,-1,-1,-1,-1
4,6,3,4,3,8,6,10,3,0,3,9,10,9,3,-1
10,9,4,6,10,4,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1
4,9,5,7,6,11,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1
0,8,3,4,9,5,11,7,6,-1,-1,-1,-1,-1,-1,-1
5,0,1,5,4,0,7,6,11,-1,-1,-1,-1,-1,-1,-1
11,7,6,8,3,4,3,5,4,3,1,5,-1,-1,-1,-1
9,5,4,10,1,2,7,6,11,-1,-1,-1,-1,-1,-1,-1
6,11,7,1,2,10,0,8,3,4,9,5,-1,-1,-1,-1
7,6,11,5,4,10,4,2,10,4,0,2,-1,-1,-1,-1
3,4,8,3,5,4,3,2,5,10,5,2,11,7,6,-1
7,2,3,7,6,2,5,4,9,-1,-1,-1,-1,-1,-1,-1
9,5,4,0,8,6,0,6,2,6,8,7,-1,-1,-1,-1
3,6,2,3,7,6,1,5,0,5,4,0,-1,-1,-1,-1
6,2,8,6,8,7,2,1,8,4,8,5,1,5,8,-1
9,5,4,10,1,6,1,7,6,1,3,7,-1,-1,-1,-1
1,6,10,1,7,6,1,0,7,8,7,0,9,5,4,-1
4,0,10,4,10,5,0,3,10,6,10,7,3,7,10,-1
7,6,10,7,10,8,5,4,10,4,8,10,-1,-1,-1,-1
6,9,5,6,11,9,11,8,9,-1,-1,-1,-1,-1,-1,-1
3,6,11,0,6,3,0,5,6,0,9,5,-1,-1,-1,-1
0,11,8,0,5,11,0,1,5,5,6,11,-1,-1,-1,-1
6,11,3,6,3,5,5,3,1,-1,-1,-1,-1,-1,-1,-1
1,2,10,9,5,11,9,11,8,11,5,6,-1,-1,-1,-1
0,11,3,0,6,11,0,9,6,5,6,9,1,2,10,-1
11,8,5,11,5,6,8,0,5,10,5,2,0,2,5,-1
6,11,3,6,3,5,2,10,3,10,5,3,-1,-1,-1,-1
5,8,9,5,2,8,5,6,2,3,8,2,-1,-1,-1,-1
9,5,6,9,6,0,0,6,2,-1,-1,-1,-1,-1,-1,-1
1,5,8,1,8,0,5,6,8,3,8,2,6,2,8,-1
1,5,6,2,1,6,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1
1,3,6,1,6,10,3,8,6,5,6,9,8,9,6,-1
10,1,0,10,0,6,9,5,0,5,6,0,-1,-1,-1,-1
0,3,8,5,6,10,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1
10,5,6,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1
11,5,10,7,5,11,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1
11,5,10,11,7,5,8,3,0,-1,-1,-1,-1,-1,-1,-1
5,11,7,5,10,11,1,9,0,-1,-1,-1,-1,-1,-1,-1
10,7,5,10,11,7,9,8,1,8,3,1,-1,-1,-1,-1
11,1,2,11,7,1,7,5,1,-1,-1,-1,-1,-1,-1,-1
0,8,3,1,2,7,1,7,5,7,2,11,-1,-1,-1,-1
9,7,5,9,2,7,9,0,2,2,11,7,-1,-1,-1,-1
7,5,2,7,2,11,5,9,2,3,2,8,9,8,2,-1
2,5,10,2,3,5,3,7,5,-1,-1,-1,-1,-1,-1,-1
8,2,0,8,5,2,8,7,5,10,2,5,-1,-1,-1,-1
9,0,1,5,10,3,5,3,7,3,10,2,-1,-1,-1,-1
9,8,2,9,2,1,8,7,2,10,2,5,7,5,2,-1
1,3,5,3,7,5,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1
0,8,7,0,7,1,1,7,5,-1,-1,-1,-1,-1,-1,-1
9,0,3,9,3,5,5,3,7,-1,-1,-1,-1,-1,-1,-1
9,8,7,5,9,7,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1
5,8,4,5,10,8,10,11,8,-1,-1,-1,-1,-1,-1,-1
5,0,4,5,11,0,5,10,11,11,3,0,-1,-1,-1,-1
0,1,9,8,4,10,8,10,11,10,4,5,-1,-1,-1,-1
10,11,4,10,4,5,11,3,4,9,4,1,3,1,4,-1
2,5,1,2,8,5,2,11,8,4,5,8,-1,-1,-1,-1
0,4,11,0,11,3,4,5,11,2,11,1,5,1,11,-1
0,2,5,0,5,9,2,11,5,4,5,8,11,8,5,-1
9,4,5,2,11,3,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1
2,5,10,3,5,2,3,4,5,3,8,4,-1,-1,-1,-1
5,10,2,5,2,4,4,2,0,-1,-1,-1,-1,-1,-1,-1
3,10,2,3,5,10,3,8,5,4,5,8,0,1,9,-1
5,10,2,5,2,4,1,9,2,9,4,2,-1,-1,-1,-1
8,4,5,8,5,3,3,5,1,-1,-1,-1,-1,-1,-1,-1
0,4,5,1,0,5,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1
8,4,5,8,5,3,9,0,5,0,3,5,-1,-1,-1,-1
9,4,5,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1
4,11,7,4,9,11,9,10,11,-1,-1,-1,-1,-1,-1,-1
0,8,3,4,9,7,9,11,7,9,10,11,-1,-1,-1,-1
1,10,11,1,11,4,1,4,0,7,4,11,-1,-1,-1,-1
3,1,4,3,4,8,1,10,4,7,4,11,10,11,4,-1
4,11,7,9,11,4,9,2,11,9,1,2,-1,-1,-1,-1
9,7,4,9,11,7,9,1,11,2,11,1,0,8,3,-1
11,7,4,11,4,2,2,4,0,-1,-1,-1,-1,-1,-1,-1
11,7,4,11,4,2,8,3,4,3,2,4,-1,-1,-1,-1
2,9,10,2,7,9,2,3,7,7,4,9,-1,-1,-1,-1
9,10,7,9,7,4,10,2,7,8,7,0,2,0,7,-1
3,7,10,3,10,2,7,4,10,1,10,0,4,0,10,-1
1,10,2,8,7,4,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1
4,9,1,4,1,7,7,1,3,-1,-1,-1,-1,-1,-1,-1
4,9,1,4,1,7,0,8,1,8,7,1,-1,-1,-1,-1
4,0,3,7,4,3,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1
4,8,7,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1
9,10,8,10,11,8,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1
3,0,9,3,9,11,11,9,10,-1,-1,-1,-1,-1,-1,-1
0,1,10,0,10,8,8,10,11,-1,-1,-1,-1,-1,-1,-1
3,1,10,11,3,10,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1
1,2,11,1,11,9,9,11,8,-1,-1,-1,-1,-1,-1,-1
3,0,9,3,9,11,1,2,9,2,11,9,-1,-1,-1,-1
0,2,11,8,0,11,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1
3,2,11,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1
2,3,8,2,8,10,10,8,9,-1,-1,-1,-1,-1,-1,-1
9,10,2,0,9,2,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1
2,3,8,2,8,10,0,1,8,1,10,8,-1,-1,-1,-1
1,10,2,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1
1,3,8,9,1,8,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1
0,9,1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1
0,3,8,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1
-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1
"""

TRI_TABLE = np.array(
    [[int(v) for v in row.split(",")]
     for row in _TRI_TABLE_TEXT.strip().splitlines()],
    dtype=np.int8)
assert TRI_TABLE.shape == (256, 16), "marching-cubes table is malformed"


class Mesh:
    """A triangle mesh with optional per-vertex scalar payload."""

    __slots__ = ("vertices", "faces", "values", "meta")

    def __init__(self, vertices: np.ndarray, faces: np.ndarray,
                 values: Optional[np.ndarray] = None,
                 meta: Optional[Dict[str, object]] = None):
        self.vertices = np.ascontiguousarray(vertices, dtype=np.float64).reshape(-1, 3)
        self.faces = np.ascontiguousarray(faces, dtype=np.int64).reshape(-1, 3)
        self.values = values
        self.meta: Dict[str, object] = meta or {}

    @property
    def nverts(self) -> int:
        return int(self.vertices.shape[0])

    @property
    def nfaces(self) -> int:
        return int(self.faces.shape[0])

    def is_empty(self) -> bool:
        return self.nfaces == 0

    def signed_volume(self) -> float:
        """Enclosed volume via the divergence theorem (angstrom^3).

        Positive means the triangle winding gives outward normals.
        """
        if self.nfaces == 0:
            return 0.0
        v = self.vertices
        a, b, c = v[self.faces[:, 0]], v[self.faces[:, 1]], v[self.faces[:, 2]]
        return float(np.einsum("ij,ij->i", a, np.cross(b, c)).sum() / 6.0)

    def area(self) -> float:
        if self.nfaces == 0:
            return 0.0
        v = self.vertices
        a, b, c = v[self.faces[:, 0]], v[self.faces[:, 1]], v[self.faces[:, 2]]
        return float(0.5 * np.linalg.norm(np.cross(b - a, c - a), axis=1).sum())

    def face_normals(self) -> np.ndarray:
        v = self.vertices
        a, b, c = v[self.faces[:, 0]], v[self.faces[:, 1]], v[self.faces[:, 2]]
        n = np.cross(b - a, c - a)
        ln = np.linalg.norm(n, axis=1, keepdims=True)
        return n / np.where(ln > 0, ln, 1.0)

    def flip(self) -> "Mesh":
        self.faces = self.faces[:, ::-1].copy()
        return self

    def translate(self, delta) -> "Mesh":
        self.vertices = self.vertices + np.asarray(delta, dtype=np.float64)
        return self

    def bounds(self) -> Tuple[np.ndarray, np.ndarray]:
        if self.nverts == 0:
            z = np.zeros(3)
            return z, z
        return self.vertices.min(axis=0), self.vertices.max(axis=0)

    def check_watertight(self) -> Dict[str, int]:
        """Count how many edges are shared by 1, 2 or more triangles.

        A closed surface has only 2-shared edges.  Isosurfaces clipped by the
        grid boundary legitimately have 1-shared (boundary) edges; anything
        with >2 indicates a table or dedup bug.
        """
        if self.nfaces == 0:
            return {"boundary": 0, "manifold": 0, "nonmanifold": 0}
        f = self.faces
        e = np.concatenate([f[:, [0, 1]], f[:, [1, 2]], f[:, [2, 0]]], axis=0)
        e = np.sort(e, axis=1)
        _, counts = np.unique(e, axis=0, return_counts=True)
        return {
            "boundary": int((counts == 1).sum()),
            "manifold": int((counts == 2).sum()),
            "nonmanifold": int((counts > 2).sum()),
        }


def extract_isosurface(grid: Grid, level: float, negative: bool = False,
                       compute_gradient_normals: bool = False
                       ) -> Mesh:
    """Extract the isosurface of ``grid`` at ``level``.

    ``negative=True`` extracts the surface of the region ``field < -|level|``
    (the opposite orbital phase) with outward-pointing normals.
    """
    level = float(level)
    if negative:
        data = -grid.data
        iso = abs(level)
    else:
        data = grid.data
        iso = level

    verts_idx, faces = _march(data, iso)
    if verts_idx.shape[0] == 0:
        return Mesh(np.zeros((0, 3)), np.zeros((0, 3), dtype=np.int64),
                    meta={"level": level, "negative": negative, "empty": True})

    vertices = grid.index_to_cart(verts_idx)
    mesh = Mesh(vertices, faces, meta={
        "level": float(level),
        "negative": bool(negative),
        "grid_shape": tuple(int(x) for x in grid.shape),
    })
    if compute_gradient_normals:
        mesh.meta["vertex_normals"] = _gradient_normals(grid, verts_idx, negative)
    mesh.meta["index_vertices"] = verts_idx
    return mesh


def _march(data: np.ndarray, iso: float) -> Tuple[np.ndarray, np.ndarray]:
    """Core marching cubes in index space; returns fractional-index vertices."""
    n0, n1, n2 = data.shape
    if n0 < 2 or n1 < 2 or n2 < 2:
        return np.zeros((0, 3)), np.zeros((0, 3), dtype=np.int64)

    # "inside" == field > iso, so the standard table's low bit convention
    # (bit set when the corner is *below* the level) is reproduced by testing
    # data < iso.  The resulting winding is corrected once, below.
    below = data < iso

    cube_index = np.zeros((n0 - 1, n1 - 1, n2 - 1), dtype=np.uint8)
    for bit, (di, dj, dk) in enumerate(_CORNERS):
        sl = below[di:di + n0 - 1, dj:dj + n1 - 1, dk:dk + n2 - 1]
        cube_index |= (sl.astype(np.uint8) << np.uint8(bit))

    active = (cube_index != 0) & (cube_index != 255)
    if not active.any():
        return np.zeros((0, 3)), np.zeros((0, 3), dtype=np.int64)

    ci = np.nonzero(active)
    cells = np.stack(ci, axis=1).astype(np.int64)          # (M, 3)
    codes = cube_index[ci]                                  # (M,)

    tri = TRI_TABLE[codes][:, :15].reshape(-1, 5, 3)        # (M, 5, 3)
    valid = tri[:, :, 0] >= 0                               # (M, 5)
    tri_edges = tri[valid].astype(np.int64)                 # (T, 3)
    tri_cells = np.repeat(cells[:, None, :], 5, axis=1)[valid]   # (T, 3)

    n_tri = tri_edges.shape[0]
    if n_tri == 0:
        return np.zeros((0, 3)), np.zeros((0, 3), dtype=np.int64)

    e_flat = tri_edges.reshape(-1)                          # (3T,)
    c_flat = np.repeat(tri_cells, 3, axis=0)                # (3T, 3)

    anchor = c_flat + _EDGE_ANCHOR[e_flat]                  # (3T, 3)
    axis = _EDGE_AXIS[e_flat]                               # (3T,)
    key = ((anchor[:, 0] * n1 + anchor[:, 1]) * n2 + anchor[:, 2]) * 3 + axis

    uniq, inverse = np.unique(key, return_inverse=True)
    faces = inverse.reshape(-1, 3).astype(np.int64)

    # Decode unique edge keys back to (anchor, axis).
    u_axis = uniq % 3
    rest = uniq // 3
    a2 = rest % n2
    rest //= n2
    a1 = rest % n1
    a0 = rest // n1

    step = np.zeros((uniq.size, 3), dtype=np.int64)
    step[np.arange(uniq.size), u_axis] = 1
    b0, b1, b2 = a0 + step[:, 0], a1 + step[:, 1], a2 + step[:, 2]

    v0 = data[a0, a1, a2]
    v1 = data[b0, b1, b2]
    denom = v1 - v0
    with np.errstate(divide="ignore", invalid="ignore"):
        t = (iso - v0) / denom
    t = np.where(np.abs(denom) < 1e-30, 0.5, t)
    t = np.clip(t, 0.0, 1.0)

    verts = np.stack([a0, a1, a2], axis=1).astype(np.float64)
    verts += t[:, None] * step.astype(np.float64)

    # With "bit set when the corner is below the level", the Lorensen table
    # already winds triangles counter-clockwise seen from outside the region
    # field > iso.  Verified against an analytic sphere (enclosed volume comes
    # out positive and within 0.3% of 4/3 pi r^3); see tests/test_isosurface.py.
    return verts, np.ascontiguousarray(faces)


def _gradient_normals(grid: Grid, verts_idx: np.ndarray,
                      negative: bool) -> np.ndarray:
    """Analytic vertex normals from the field gradient (better shading than
    face averaging and exactly perpendicular to the true isosurface)."""
    gx, gy, gz = grid.gradient()
    gg = Grid(grid.origin, grid.axes, gx)
    nx = gg.interpolate_index(verts_idx, mode="nearest")
    gg = Grid(grid.origin, grid.axes, gy)
    ny = gg.interpolate_index(verts_idx, mode="nearest")
    gg = Grid(grid.origin, grid.axes, gz)
    nz = gg.interpolate_index(verts_idx, mode="nearest")
    n = np.stack([nx, ny, nz], axis=1)
    # Outward normal points down the gradient of the enclosed region.
    n = -n if not negative else n
    ln = np.linalg.norm(n, axis=1, keepdims=True)
    return n / np.where(ln > 1e-30, ln, 1.0)


# ---------------------------------------------------------------------------
# Post-processing
# ---------------------------------------------------------------------------
def smooth_taubin(mesh: Mesh, iterations: int = 5, lam: float = 0.5,
                  mu: float = -0.53) -> Mesh:
    """Taubin lambda/mu smoothing: removes marching-cubes staircase without
    the volume shrinkage of plain Laplacian smoothing.

    Off by default.  It changes vertex positions, so any figure that used it
    records the fact in the manifest.
    """
    if mesh.nfaces == 0 or iterations <= 0:
        return mesh
    v = mesh.vertices.copy()
    f = mesh.faces
    n = v.shape[0]

    e = np.concatenate([f[:, [0, 1]], f[:, [1, 2]], f[:, [2, 0]]], axis=0)
    e = np.concatenate([e, e[:, ::-1]], axis=0)
    e = np.unique(e, axis=0)
    src, dst = e[:, 0], e[:, 1]
    deg = np.bincount(src, minlength=n).astype(np.float64)
    deg[deg == 0] = 1.0

    for it in range(iterations * 2):
        factor = lam if it % 2 == 0 else mu
        acc = np.zeros_like(v)
        np.add.at(acc, src, v[dst])
        avg = acc / deg[:, None]
        v += factor * (avg - v)
    mesh.vertices = v
    mesh.meta["smoothing"] = {"method": "taubin", "iterations": iterations,
                              "lambda": lam, "mu": mu}
    return mesh


def decimate_grid_for_preview(grid: Grid, factor: int) -> Grid:
    from .grids import downsample
    return downsample(grid, factor)


def sample_field_on_mesh(mesh: Mesh, field: Grid, mode: str = "constant",
                         fill_value: float = 0.0) -> np.ndarray:
    """Sample a second scalar field at the mesh vertices.

    This is the operation behind ESP-mapped density surfaces and NCI
    colouring.  It is trilinear interpolation of the *field* at the *surface*
    vertices -- not an isosurface of the field, which would be a different
    (and frequently misreported) quantity.
    """
    return field.interpolate(mesh.vertices, fill_value=fill_value, mode=mode)


def largest_components(mesh: Mesh, min_faces: int = 12) -> Mesh:
    """Drop tiny disconnected specks (grid noise) from an isosurface."""
    if mesh.nfaces == 0:
        return mesh
    n = mesh.nverts
    parent = np.arange(n)

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for a, b, c in mesh.faces:
        for u, v in ((a, b), (b, c)):
            ru, rv = find(u), find(v)
            if ru != rv:
                parent[ru] = rv
    roots = np.array([find(i) for i in range(n)])
    face_root = roots[mesh.faces[:, 0]]
    uniq, counts = np.unique(face_root, return_counts=True)
    keep_roots = set(uniq[counts >= min_faces].tolist())
    keep = np.array([r in keep_roots for r in face_root])
    if keep.all():
        return mesh
    faces = mesh.faces[keep]
    used = np.unique(faces)
    remap = -np.ones(n, dtype=np.int64)
    remap[used] = np.arange(used.size)
    mesh.vertices = mesh.vertices[used]
    mesh.faces = remap[faces]
    if isinstance(mesh.meta.get("vertex_normals"), np.ndarray):
        mesh.meta["vertex_normals"] = mesh.meta["vertex_normals"][used]
    if isinstance(mesh.meta.get("index_vertices"), np.ndarray):
        mesh.meta["index_vertices"] = mesh.meta["index_vertices"][used]
    mesh.meta["pruned_components"] = int((~keep).sum())
    return mesh
