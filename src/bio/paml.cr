require "./paml/control"
require "./paml/report"
require "./paml/rates"
require "./paml/runner"
require "./paml/codeml"
require "./paml/baseml"
require "./paml/yn00"

# PAML (Phylogenetic Analysis by Maximum Likelihood): control files, report
# parsers, and runners for codeml, baseml, and yn00.
#
# ```
# report = Bio::PAML::Codeml::Report.open("results.txt")
# report.models.each { |model| puts "#{model.name}\t#{model.lnl}\t#{model.omega}" }
# report.significant # M0 against M3, M1a against M2a, or M7 against M8
#
# rates = Bio::PAML::Rates.open("rates")
# rates.max_by(&.rate).position
# ```
#
# The parsers read the report files the programs write (`outfile`):
# `Codeml::Report` (codon and amino acid models, with site models and their
# empirical Bayes tables), `Baseml::Report`, `Yn00::Report`, and the `Rates`
# file of `RateAncestor = 1` runs. None of them needs PAML installed.
# `Control` builds and reads control files, and the `Runner`s (`Codeml`,
# `Baseml`, `Yn00`) write one with the alignment and tree into a temporary
# directory and run the program through `Bio::Command`.
#
# ## Coordinates
#
# Site positions are PAML's: one-based, counting codons for codon models and
# residues otherwise, in the alignment the program analysed (after
# `cleandata` removed columns). `PositiveSite#span` and `Rates::Site#span`
# give the zero-based `Bio::Span`.
#
# ## Differences from BioRuby
#
# * Parameters are a `Control` with `String` keys and checked values instead
#   of a `Hash` of `Symbol`s; a value that could break the control file (a
#   space, `*`, `=`, a newline) raises `ArgumentError`, and `nil` removes an
#   option. Options keep the order they were set in, not BioRuby's fixed
#   order. `load_parameters` is `Control.parse`, `dump_parameters` is
#   `Control#to_s`, and the obsolete `create_control_file` and `options` are
#   left out.
# * `Codeml::Report` reads single-model reports into the same `Model` as
#   multi-model ones instead of a separate `ReportSingle`, reads every site
#   class (BioRuby takes the first three) and the empirical Bayes tables of
#   each model, and returns `nil` instead of raising when a report has no
#   such table or `significant` does not apply. Values are typed: a missing
#   `kappa` or `alpha` is `nil`, not `0.0`. `Model#to_s` includes its
#   `Model N:` heading. BioRuby's `lnL` and `dN_dS` are `lnl` and `omega`.
# * `Baseml::Report` and `Yn00::Report` are new; BioRuby's are empty classes.
# * `Rates` is a list of `Rates::Site` records (BioRuby's hashes with
#   `:freq`, `:data`, and `:rate`), reads any number of categories, and
#   accepts gaps and other characters in the site data.
# * The runners write PAML's sequential alignment format with two spaces
#   after each name (`Runner.sequential`) instead of BioRuby's 10-character
#   PHYLIP names, raise `ArgumentError` for rows of unequal length, and
#   raise `Bio::CommandError` when the program fails, where BioRuby ignored
#   the exit status.
module Bio::PAML
end
