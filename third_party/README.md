# Third-party code

Copied, not edited here.

- `CDT/`: constrained Delaunay triangulation, https://github.com/artem-ogre/CDT,
  Mozilla Public License 2.0 (`CDT/LICENSE`). Taken from cdtr af5dd44
  (hypertidy/cdtr, `src/CDT`), which removed a `#pragma GCC diagnostic` block from
  `Triangulation.h`. `predicates.h` is by William C. Lenthe, BSD 3-clause (in
  its header).
- `polymer/overlay.hpp`: labels triangles with the features covering them,
  https://github.com/hypertidy/polymer 5f7f6c2, MIT (`polymer/LICENSE`).
