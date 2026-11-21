require "./blast/report"
require "./blast/reader"
require "./blast/text"
require "./blast/wublast"
require "./blast/rpsblast"
require "./blast/bl2seq"
require "./blast/tabular"
require "./blast/runner"

# BLAST reports and the BLAST+ runner.
#
# The report model is `Report` → `Iteration` → `Hit` → `Hsp`, the same for
# every layout. `TextReader` (`-outfmt 0`), `TabularReader` (`-outfmt 6`
# and `7`), and `XMLReader` (`-outfmt 5`, in `bio-crystal/bio/blast/xml`)
# stream one report per query; `Bio::Blast.reader`, `.open`, and
# `.reports` detect the layout. `Runner` runs a local BLAST+ program and
# parses its output. None of the readers needs BLAST+ installed.
#
# ```
# Bio::Blast.open("hits.tsv") do |reader|
#   reader.each do |report|
#     report.hits.each do |hit|
#       best = hit.hsps.first
#       puts "#{report.query_id}\t#{hit.hit_id}\t#{best.evalue}\t#{best.query_span.to_range}"
#     end
#   end
# end
# ```
#
# See `Hsp` for coordinates and `Report` for what each layout fills in.
#
# ## Differences from BioRuby
#
# * One model for every layout instead of `Bio::Blast::Report` (XML and
#   tabular) and `Bio::Blast::Default::Report` (text). A field a layout does
#   not give is `nil`, never a guessed value: the tabular `query_def` is the
#   `# Query:` comment, not the query identifier.
# * One report per query. BioRuby's XML `Report#reports` split is how every
#   reader works, so `Bio::Blast.reports` returns the same list for XML and
#   the other layouts.
# * Text references drop their `Reference:` label, and text E-values written
#   as `e-110` read as `1.0e-110`. Text `kappa`, `lambda`, and `entropy` are
#   the gapped values, as in XML; the ungapped ones are
#   `Statistics#ungapped_kappa` and so on.
# * Coordinates of XML HSPs on negative frames are in alignment order, as in
#   the other layouts; spans are zero-based `Bio::Span`s.
# * The REXML and XMLParser back ends are replaced by libxml2's streaming
#   reader, and `Bio::Blast` as a runner (`blastall`) by `Runner` (BLAST+).
module Bio::Blast
end
