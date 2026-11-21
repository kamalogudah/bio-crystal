# Contracts

Behavioral rules that the types named in each section follow and their specs check.

## Packed sequences and views

Covers `Bio::Residues`, `Bio::Residues::View`, `Bio::PackedSequence`,
`Bio::FileSequence`, and `Bio::RemoteSequence`.

**Immutability.** A residues source never changes after it is constructed:
its packed data, run lists, layout, and size are fixed. `PackedSequence#data`
is a read-only `Slice`. A source is therefore safe to share between fibers and
to use as a `Hash` key (equality and `#hash` are by residues). The only
mutable state a source has is a cache of already-read blocks (`FileSequence`
keeps one block, `RemoteSequence` a few); caches are replaced, never edited,
and `RemoteSequence` guards its list with a mutex.

**Views.** `[]`, `reverse`, `forward_complement`, `reverse_complement`, `rna`,
and `dna` return `Residues::View`, a struct of the source, an offset, a size,
and three flags. Making a view allocates no heap memory. A view of a view
refers to the original source (the operations compose into the flags and
offset), so depth costs nothing. A view reads through to its source each time
it is read and never caches residues.

**Lifetime.** A view holds a strong reference to its source. The source, and
all the memory it owns, stays alive as long as any view does, however small:
a one-residue view of a chromosome keeps the chromosome. `#to_s`, `#to_bytes`,
`#to_na`, and `#to_sequence` copy the residues, and the copy owns its memory
and does not refer to the source. Nothing here uses `Pointer`s into memory it
does not own, so a view cannot dangle.

**Buffers.** Residues are read into buffers the caller owns (`#read`,
`#to_bytes`) or are yielded in a reused buffer that is valid only inside the
block (`#each_chunk`). A method that returns `Bytes` returns a new one that no
other object refers to.

**Indexing.** Positions are zero-based byte offsets and sizes are `Int64`.
`[start, count]` and `[range]` follow `String#byte_slice`: a negative start
counts from the end, a count past the end is truncated, and `IndexError` is
raised for a start outside `0..size` or a negative count. A view that is empty
is not an error. `byte_at?` and `[]?` return `nil` outside the sequence.

**Origins that change.** `FileSequence` and `RemoteSequence` check their origin
when they read, never when they are made or when a view is made:

- `Residues::StaleSourceError`: the file's size or modification time changed,
  its line layout no longer matches, or the remote answered with another
  record version or a different number of residues than its declared size.
- `Residues::UnavailableSourceError`: the file is gone or unreadable, or the
  service could not be reached; the underlying error is the `cause`.

Both carry `origin` (the path or the service and accession). Neither is
cached, and a later read tries again, so a source can recover if its origin is
restored. A file edited in place without changing its size, modification time,
or line layout cannot be detected.

**Dependencies.** The core has no runtime dependency and loads no HTTP code.
Remote fetching through the NCBI client is opt-in:
`require "bio-crystal/bio/remote_sequence/ncbi"`.
