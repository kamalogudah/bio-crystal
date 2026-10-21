# 1.0 release review

This is the release review for issue #29. It records the state of the checkout;
it is not a 1.0.0 tag or a claim that remote CI has passed.

## Package and distribution terms

- The shard's `shard.yml` declares MIT for original Crystal code and Crystal
  `>= 1.21.1`. It has no runtime shard dependencies; Ameba is a development
  dependency.
- Implementation files live in `src/bio/`; `src/bio-crystal/bio/` provides the
  selective require entry points. Both trees are part of the package.
- The 95 imported-file rows in `LICENSES/provenance.md` cover 92 fixtures and
  three BioRuby notice files. Each destination is tracked and its SHA-256
  matches the manifest. The repository contains 194 tracked fixture files in
  total; other fixtures are original or generated as explained in the manifest.
- `LICENSE`, `NOTICE`, `LICENSES/`, source, specs, fixtures, and examples are
  tracked. Include this review note in the release commit. Generated `docs/`, `bin/`, installed
  `lib/`, and benchmark output are ignored and are not part of the Git package.
- The MIT metadata covers original code. BioRuby material uses its BSDL option
  with its preserved notices; the FASTQ examples carry their own permission and
  citation; the UniProtKB records require CC BY 4.0 attribution. The terms and
  destinations are recorded per file in `LICENSES/provenance.md` and `NOTICE`.
  NCBI and INSDC data policies are cited there. Do not treat `license: MIT` as
  relicensing imported material.

## API freeze

The supported public API is the documented `Bio::` types, constants, methods,
and selective require entry points in `README.md` and generated Crystal docs.
`CONTRACTS.md` records semantics and `MIGRATION.md` records deliberate BioRuby
differences and unsupported formats. `require "bio-crystal"` and documented
`bio-crystal/bio/...` entry points are part of the compatibility promise.
Crystal 1.21.1 is the minimum supported compiler; raising it is a breaking
change. The semantic versioning policy in `README.md` takes effect at the
1.0.0 tag. Until then `Bio::VERSION` and `shard.yml` remain at 0.1.0.

## Checks before tagging

The local Crystal 1.21.1 review passed `crystal spec --tag '~network'` (1,941
examples, 0 failures, 1 pending local BLAST+ example), the imported-file
manifest check, `crystal tool format --check`, `crystal docs`, and compilation
and execution of `examples/fasta_transform.cr` with round-trip parsing.

Before tagging, run the full CI workflow on the proposed release commit. It
checks offline specs and example/benchmark compilation on Linux and macOS with
Crystal 1.21.1 and latest, plus formatting, Ameba, and API docs. Confirm every
job passes, then set both `shard.yml` and `Bio::VERSION` to `1.0.0`, update the
README version example, rerun CI on that exact commit, and tag it. Network specs
remain separately tagged and excluded from the offline release gate.
