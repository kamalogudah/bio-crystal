require "./tree"
require "./db/newick"
require "./alignment"
require "./phylo/distance"
require "./phylo/construct"
require "./phylo/edit"
require "./phylo/parsimony"
require "./phylo/consensus"
require "./phylo/bootstrap"
require "./phylo/draw"

# Phylogenetic tree construction, comparison, editing, and drawing over
# `Bio::Tree`.
#
# * `Distance` calculators (`IdentityDistance`, `JukesCantor`, `Kimura2P`,
#   `PoissonDistance`, `KimuraProtein`) give a `DistanceMatrix` from an alignment;
#   `Construct.upgma` and `Construct.neighbor_joining` build trees from it.
# * `Parsimony` scores trees and searches by stepwise addition; `NNI` lists
#   and climbs nearest-neighbor interchanges.
# * `Consensus` (strict, majority, greedy, Adam) and `Bootstrap` (column
#   resampling and support).
# * Tree editing is on `Bio::Tree` itself: `#root_on_branch`, `#root_at`,
#   `#root_with_outgroup`, `#root_at_midpoint`, `#ladderize`, `#prune`, `#collapse`,
#   `#collapse_short`, `#collapse_support`, `#trace`.
# * `ASCII.draw` and `SVG.render` (also `Tree#to_ascii` and `Tree#to_svg`).
# * PhyloXML, NeXML, and CDAO are in `bio-crystal/bio/phylo/xml`, which needs
#   libxml2 and is not loaded by `require "bio-crystal"`.
#
# Everything is deterministic: ties go to the lowest index, and randomness
# comes only from a `Random` you pass.
module Bio::Phylo
end
