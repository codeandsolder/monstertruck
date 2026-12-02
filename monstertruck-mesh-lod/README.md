# Monstertruck mesh LOD

Offline indexed mesh preparation and optimization without a dependency on CAD topology or GPU execution. `CompactMesh` retains original vertex identity and packs caller-defined attributes in first-use order; `index_lods` returns index-only tiers in the original vertex array, with errors in source coordinate units. Cluster inputs retain source provenance and expose the backend's material, coverage and lock policies. Geometric boundary locks and normal cones are shared by all consumers.

The meshoptimizer-rs backend remains the simplification and cluster-DAG implementation. This crate owns the common preparation and policy-independent geometry algorithms, and is the integration point for future primitive-aware simplification. It neither owns a GPU buffer nor chooses camera-dependent render or collision LODs.
