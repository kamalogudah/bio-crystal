require "../../../spec_helper"

# Every spec in this directory restates BioRuby's test/unit/bio/db/kegg cases
# on original, invented entries in spec/fixtures/kegg (KEGG's own records
# are not redistributable; see LICENSES/provenance.md).

def kegg_fixture(name : String) : String
  File.read(fixture_path("kegg", name))
end
