require "./meme/motif"
require "./meme/mast"

# MEME suite output: MEME motifs and MAST hit lists, and a MAST runner.
#
# ```
# motifs = Bio::Meme::MotifFile.open("meme.txt").motifs
# motifs.map { |motif| {motif.alt_id, motif.width, motif.evalue} }
# # => [{"MEME-1", 12, 4.0e-32}, {"MEME-2", 14, 28.0}]
#
# Bio::Meme::Mast::Report.open("hits.txt").each do |hit|
#   puts "#{hit.sequence_name}\t#{hit.motif}\t#{hit.strand}\t#{hit.span}"
# end
# ```
#
# `MotifFile` reads MEME text reports (`meme.txt`) and MEME's minimal motif
# format into `Motif`s with their letter-probability matrices and sites.
# `Mast::Report` reads MAST hit lists into `Mast::Hit`s, and `Mast` runs
# MAST through `Bio::Command`. None of the parsers needs the MEME suite
# installed. MEME itself has no runner yet: it writes a directory of
# reports, which `MotifFile` reads.
#
# ## Coordinates
#
# MEME and MAST positions are one-based and inclusive, on the sequence as
# given, and a site or hit on the `-` strand has the same start and end as
# one on `+` (its leftmost and rightmost positions); only the strand
# differs. MEME prints a site and its flanks in the motif's orientation,
# reverse complemented on `-`. `Site#span` and `Mast::Hit#span` give the
# zero-based `Bio::Span` with `Bio::Strand::Forward`, `Reverse`, or
# `Unstranded` (proteins, or searches of one strand without a sign).
#
# ## Differences from BioRuby
#
# * BioRuby's `Bio::Meme::Motif` is a MAST hit; here that is
#   `Bio::Meme::Mast::Hit`, and `Bio::Meme::Motif` is a MEME motif, which
#   BioRuby does not read. `Hit#strand` is a `Bio::Strand` instead of a
#   string, and `Hit#length` counts both ends (BioRuby's is one less).
# * `Mast::Report` reads MAST 5 hit lists (with motif identifiers and
#   scores) as well as MAST 4 ones, and raises `Bio::ParseError` instead of
#   `RuntimeError`.
# * `Mast` takes the files as arguments and options as an argument array,
#   and runs without a shell (see `Mast`).
module Bio::Meme
end
