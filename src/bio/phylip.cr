require "./phylip/alignment"
require "./phylip/distance_matrix"

# PHYLIP alignment and distance matrix files.
#
# ```
# phylip = Bio::Phylip::PhylipFormat.new(File.read("infile"))
# phylip.alignment.names # => ["Alpha", "Beta", "Gamma 1", ...]
#
# matrix = Bio::Phylip::DistanceMatrix.new(File.read("outfile"))
# matrix["Alpha", "Beta"] # => 0.088872
# ```
#
# `PhylipFormat` reads one alignment data set, interleaved or sequential,
# into a `Bio::Alignment`; `AlignmentReader` reads the many data sets of a
# bootstrap file. `DistanceMatrix` reads square and triangular distance
# matrices and writes them as `dnadist` does; `DistanceMatrixReader` reads
# several. The alignment writers are `Bio::Alignment#output(:phylip)` and
# `(:phylipnon)`.
#
# PHYLIP programs are interactive (they take options as menu answers), so
# there is no runner: write `infile` with these classes, run the program,
# and read `outfile`.
#
# ## Conventions
#
# * Names are PHYLIP's strict 10-character field by default
#   (`Names::Strict`), which may hold spaces; `Names::Relaxed` reads names up
#   to the first whitespace, of any length.
# * PHYLIP numbers sites from 1; a `Bio::Alignment` counts columns from 0.
#   Residues are kept as written, including `-`, `?`, and `.` (same as the
#   first sequence), except spaces and digits, which PHYLIP ignores.
# * Distance matrix indices are zero-based, in file order.
#
# ## Differences from BioRuby
#
# * Names are strict 10-character fields by default; BioRuby splits at the
#   first run of spaces, which breaks names such as `"Gamma 1"` (use
#   `names: :relaxed` for that behaviour).
# * Layout detection tries both layouts instead of looking only at the
#   second line, and a data set whose rows do not match the header raises
#   `Bio::ParseError` instead of returning short rows.
# * `DistanceMatrix` reads lower- and upper-triangular matrices and several
#   matrices per file, raises `Bio::ParseError` instead of `RuntimeError`,
#   holds `Array(Array(Float64))` instead of a `Matrix`, and has no
#   `original_matrix` of strings. `generate` writes values `%9.6f` as
#   `dnadist` does (BioRuby joins them with an extra space).
module Bio::Phylip
end
