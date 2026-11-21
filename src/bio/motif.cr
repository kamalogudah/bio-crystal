require "./motif/pfm"
require "./motif/pssm"
require "./motif/distribution"
require "./motif/format"
require "./motif/jaspar"
require "./motif/transfac"
require "./motif/meme"
require "./motif/alignace"
require "./motif/clusterbuster"

# Sequence motifs: position frequency matrices, log-odds scoring, scanning
# both strands, thresholds, and motif file formats.
#
# ```
# pfm = Bio::Motif::JASPAR.read(File.read("MA0004.1.jaspar")).first
# pssm = pfm.to_pssm(1.0)
# pssm.scan(sequence, pssm.threshold_fpr(1e-4)).each do |hit|
#   puts "#{hit.span.to_one_based} #{hit.strand.symbol} #{hit.score.round(2)} #{hit.site}"
# end
# ```
#
# * `PFM` holds counts and gives `#consensus`, `#degenerate_consensus`, and
#   `#information_content`; `#to_pwm` (probabilities) and `#to_pssm`
#   (log-odds scores) take pseudocounts and a `Background`.
# * `PSSM` scores sites (`#score`), scans sequences (`#scan`, `Hit`) on one
#   or both strands, and picks thresholds from the exact score
#   distribution (`#threshold_fpr`, `#threshold_fnr`, `#threshold_balanced`).
# * Formats: `JASPAR`, `TRANSFAC`, `MEME` (minimal motif format), `AlignACE`
#   (read), `ClusterBuster`; XMS (`bio-crystal/bio/motif/xms`, needs libxml2)
#   and a JASPAR REST client (`bio-crystal/bio/motif/jaspar_rest`, needs
#   HTTP) are opt-in and not loaded by `require "bio-crystal"`.
#
# ## Scores and thresholds
#
# A position's score for a letter is `log2(p / background)` where `p` is the
# letter's probability from the counts and pseudocounts (`PFM#to_pwm`), and
# a site's score is the sum, in bits. A letter with probability 0 scores
# `-Infinity`, so a site containing it never reaches a finite threshold.
#
# ## Coordinates
#
# `Hit#span` is a zero-based half-open `Bio::Span` on the sequence as
# given. A reverse-strand hit has the same span a forward hit at that place
# would have, with `Bio::Strand::Reverse`, and its `site` is the reverse
# complement of the sequence at the span; its score is the score of that
# site. `Hit#one_based` gives GFF-style coordinates.
#
# ## Ambiguous symbols
#
# Windows that contain an IUPAC ambiguity code or another letter outside
# the alphabet are skipped by default (`Ambiguity::Skip`); `Min`, `Max`, and
# `Mean` score the code as its worst, best, or background-weighted mean
# compatible letter. `U` counts as `T`; case is ignored.
module Bio::Motif
end
