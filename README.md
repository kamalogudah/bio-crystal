# bio-crystal

[![CI](https://github.com/kamalogudah/bio-crystal/actions/workflows/ci.yml/badge.svg)](https://github.com/kamalogudah/bio-crystal/actions/workflows/ci.yml)

Bioinformatics for [Crystal](https://crystal-lang.org), starting as an idiomatic port of
[BioRuby](https://github.com/bioruby/bioruby) under the familiar `Bio::` namespace.
Later versions add selected [Biopython](https://github.com/biopython/biopython) and
[BioJava](https://github.com/biojava/biojava) features. The core shard uses only the Crystal
standard library; integrations that need other shards will ship separately.

See [`plan.md`](plan.md) for the full roadmap.

## Status

**Pre-release (0.1.0 in progress). There is no sequence or file-format API yet.** Only the
APIs below exist today. Everything else in the roadmap is planned, not implemented.

| Area | Public API | Status |
| --- | --- | --- |
| Namespace and version | `Bio`, `Bio::VERSION` | available |
| Errors | `Bio::Error`, `Bio::ParseError`, `Bio::FormatDetectionError`, `Bio::NetworkError`, `Bio::CommandError` | available |
| Upstream provenance | [`LICENSES/provenance.md`](LICENSES/provenance.md), [`NOTICE`](NOTICE) | available |
| FASTA read, transform, write (first slice) | — | planned for 0.1.0 |
| Sequences, locations, features | — | planned for 0.2.0 |
| FlatFile, FASTQ, GenBank, EMBL | — | planned for 0.3.0 |
| Other BioRuby modules | — | planned for 0.4.0 to 1.x; see `plan.md` §4 |
| Biopython / BioJava additions | — | planned for 2.x; see `plan.md` §5 |

Upstream test coverage is tracked per test file in [`LICENSES/coverage.md`](LICENSES/coverage.md).

## Installation

Requires Crystal >= 1.21.1.

1. Add the dependency to your `shard.yml`:

   ```yaml
   dependencies:
     bio-crystal:
       github: kamalogudah/bio-crystal
   ```

2. Run `shards install`.

## Usage

`require "bio-crystal"` loads everything. You can also require only what you need, for example
`require "bio-crystal/bio/errors"`.

```crystal
require "bio-crystal"

puts Bio::VERSION # => "0.1.0"

begin
  raise Bio::ParseError.new("Missing '>' header", format: "FASTA", line_number: 1_i64)
rescue error : Bio::ParseError
  puts error.message     # => "Missing '>' header (format FASTA, line 1)"
  puts error.line_number # => 1
end
```

Parsers will raise these errors with the format, line or byte offset, and entry ID filled in.
API documentation is generated with `crystal docs` (see below).

## Development

```sh
crystal spec --tag '~network'          # offline specs (what CI runs)
crystal tool format --check            # formatting (use `crystal tool format` to fix)
shards install                         # fetch development dependencies (ameba)
mkdir -p bin && crystal build -o bin/ameba lib/ameba/bin/ameba.cr
bin/ameba                              # lint
crystal docs                           # API docs into ./docs (open docs/index.html)
BIO_NETWORK=1 crystal spec --tag network   # specs that contact remote services
```

CI ([`.github/workflows/ci.yml`](.github/workflows/ci.yml)) runs the offline specs on Linux and
macOS with both the latest Crystal and the minimum supported version (1.21.1). It also runs the
formatter check and ameba, and builds the API docs (uploaded as the `api-docs` artifact). Network
specs run nightly in a separate workflow.

### Spec helpers

`spec/spec_helper.cr` provides:

- `fixture_path("fasta", "example1.txt")`: absolute path under `spec/fixtures`. It raises if the
  file is missing or the path escapes the fixtures directory.
- `fixture_io("fasta", "example1.txt") { |io| ... }`: opens the fixture in binary mode for the
  block and closes it afterwards.
- `network_it "description" { ... }`: an example tagged `network`. It stays pending unless
  `BIO_NETWORK=1` is set, so a plain `crystal spec` never touches the network.

## Contributing

1. Fork the repository and create a branch from `main`.
2. Pick an issue, or open one first for anything outside [`plan.md`](plan.md).
3. Add specs under `spec/`, mirroring the `src/` layout. Cover boundary cases such as empty
   input, malformed records, and missing trailing newlines, not only the happy path.
4. Before you push, run the offline specs, the formatter check, ameba, and `crystal docs`.
5. Open a pull request that describes what changed and how you tested it.

Rules specific to this project:

- **Public API**: everything lives under `Bio::`. The core shard must not add runtime
  dependencies; put integrations that need other shards in a separate optional shard.
- **Upstream code and fixtures**: before copying any file from BioRuby or Biopython, follow the
  procedure in [`LICENSES/provenance.md`](LICENSES/provenance.md). Pin the commit and record the
  path, license, required notices, destination, and SHA-256. Copy fixtures byte for byte.
- **BioJava clean-room rule**: BioJava is LGPL-2.1. Use it only as a feature checklist. Never
  copy or translate its source, tests, or fixtures.
- **Coverage**: when porting a module, inventory the relevant upstream tests and record each one
  as `passed`, `adapted`, `unsupported`, or `deferred`, with a reason, in
  [`LICENSES/coverage.md`](LICENSES/coverage.md).
- **Network**: write specs that contact remote services with `network_it`, so the default run stays
  offline.

## License

MIT; see [`LICENSE`](LICENSE). Third-party fixtures and their notices are listed in
[`NOTICE`](NOTICE) and [`LICENSES/`](LICENSES/).

## Contributors

- [Paul Oguda](https://github.com/kamalogudah) - creator and maintainer
