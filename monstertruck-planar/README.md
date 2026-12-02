# Monstertruck planar geometry

Shared, robust predicates, oriented boundary extraction, domain validation
and constrained retriangulation for polygonal planar charts. Native recovery
and render mesh optimization use the same domain algorithms. Coordinates
are caller-supplied; this package neither recognizes a three-dimensional
plane nor snaps vertices, changes attributes or fits native curves.

All accepted replacement triangles reference existing vertex identities.
The boundary is verified against the original oriented constraint loops.
