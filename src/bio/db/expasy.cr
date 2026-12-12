require "./prosite"
require "./expasy/enzyme"
require "./expasy/prodoc"
require "./expasy/cellosaurus"

# ExPASy flat-file parsers: ENZYME (`Bio::ExPASy::Enzyme`), PROSITE
# (`Bio::ExPASy::Prosite` / `Bio::PROSITE`), PRODOC (`Bio::ExPASy::Prodoc`),
# and Cellosaurus (`Bio::ExPASy::Cellosaurus`).
#
# Opt-in XML and REST integrations:
# - `require "bio-crystal/bio/db/expasy/scan_prosite"` for `Bio::ExPASy::ScanProsite`
# - `require "bio-crystal/bio/db/expasy/rest"` for `Bio::ExPASy::REST`
module Bio::ExPASy
  alias Prosite = Bio::PROSITE
end
