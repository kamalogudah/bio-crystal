# bio-crystal

bio-crystal is a bioinformatics library for [Crystal](https://crystal-lang.org/), inspired by and porting behavior from BioRuby. It provides typed tools for working with biological sequences, common file formats, alignments, and external bioinformatics programs.

The project is currently at version 0.1.0. Consult the [coverage audit](LICENSES/coverage.md) for implementation status and the [migration guide](MIGRATION.md) for differences from BioRuby and unsupported functionality.

## Installation

Crystal 1.21.1 or newer is required. Add the shard to your project's `shard.yml`:

```yaml
dependencies:
  bio-crystal:
    github: kamalogudah/bio-crystal
    version: ~> 0.1.0
```

Run `shards install`, then require the library:

```crystal
require "bio-crystal"
```

The core has no runtime shard dependencies. Individual modules can also be loaded with selective requires, such as `require "bio-crystal/bio/data/codon_table"`.

## Working with sequences

```crystal
require "bio-crystal"

dna = Bio::Sequence::NA.new("ATGCGT")
puts dna.reverse_complement # acgcat
puts dna.translate          # MR
puts dna.gc_content
```

Sequence operations return new values. Coordinates are generally zero-based and half-open; see [CONTRACTS.md](CONTRACTS.md) for the detailed rules.

## Reading and writing FASTA

The FASTA reader streams records from an `IO`, and the writer can emit transformed records without loading the whole file:

```crystal
require "bio-crystal"

File.open("sequences.fa") do |input|
  writer = Bio::Fasta::Writer.new(STDOUT, width: 60)
  Bio::Fasta::Reader.new(input).each do |record|
    writer << record.upcase
  end
end
```

See [examples/fasta_transform.cr](examples/fasta_transform.cr) for a complete command-line example, including filtering and parse error handling:

```sh
crystal run examples/fasta_transform.cr -- spec/fixtures/fasta/example1.txt 500
```

## Features

- DNA and protein sequence operations, translation, and sequence utilities.
- Readers and writers for formats including FASTA, FASTQ, GenBank, EMBL, GFF3, and several alignment formats.
- Alignments, trees, genomic coordinates, and biological database records.
- Interfaces to external tools such as BLAST, MAFFT, and HMMER; using these interfaces requires the relevant programs to be installed separately.

Support varies by format and feature. See the [coverage audit](LICENSES/coverage.md) and [migration guide](MIGRATION.md) for details.

## Development

```sh
crystal spec --tag '~network'  # offline test suite
crystal tool format --check    # formatting
crystal docs                   # generate API documentation in docs/
```

Install development dependencies with `shards install` to use Ameba. See [Benchmarks.md](Benchmarks.md) for benchmarks and [RELEASE.md](RELEASE.md) for release checks.

## License

Original code is available under the [MIT License](LICENSE). Imported BioRuby material and data fixtures may have different terms; see [NOTICE](NOTICE) and [LICENSES/provenance.md](LICENSES/provenance.md).
