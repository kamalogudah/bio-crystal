# Phase 4: optional utilities

Issue #34's graph algorithms, restriction models, offline REBASE lookup, and upstream test
inventory are implemented. Reviewable change sets for this port are:

1. `Bio::Relation`/`Bio::Pathway`: deterministic BFS/DFS, shortest paths, spanning forest,
   subgraphs, and maximal cliques, with `spec/bio/pathway_spec.cr`.
2. Restriction cut models and fragments, with the single-strand, double-stranded, and
   sequence-range specs in `spec/bio/restriction_enzyme/`.
3. `Bio::RestrictionEnzyme::Analysis` and local `Bio::REBASE` lookup, with digest and REBASE
   specs. The integration reads local data and introduces no runtime dependency.

The upstream test inventory and per-case outcomes are in `LICENSES/coverage.md`; source and
fixture boundaries, pinned versions, notices, checksums, and destinations are in
`LICENSES/provenance.md`. Network specs remain opt-in.
