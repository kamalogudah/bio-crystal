require "./ncbi/rest"
require "./ncbi/entrez_xml"

# NCBI web services. `Bio::NCBI::REST` is the E-utilities client;
# `Bio::NCBI::EntrezXML`, `Bio::NCBI::DTD`, and `Bio::NCBI::XSD` provide
# DTD/XSD-aware Entrez XML parsing; `Bio::PubMed` builds on it.
module Bio::NCBI
end
