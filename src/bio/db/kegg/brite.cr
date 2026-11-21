require "./common"

module Bio::KEGG
  # One KEGG BRITE entry in flat-file form, read as tagged fields only
  # (`#tags`, `#get`, `#fetch`, `#field_lines`), as BioRuby's `BRITE` is.
  #
  # ```
  # brite = Bio::KEGG::BRITE.new("ENTRY       br08001                     BRITE\nNAME        Compounds\n///\n")
  # brite.entry_id      # => "br08001"
  # brite.fetch("NAME") # => "Compounds"
  # ```
  #
  # The BRITE hierarchy files (htext, with `A`, `B`, `C` level prefixes) are
  # a different format and are not read here.
  class BRITE < Entry
    FORMAT_NAME = "KEGG BRITE"

    # `NAME`.
    def definition : String?
      fetch("NAME")
    end
  end
end

Bio::FormatDetector.register(Bio::KEGG::BRITE::FORMAT_NAME) { |head| Bio::KEGG::BRITE.detect?(head) }
Bio::FlatFile::AutoDetect.register(Bio::KEGG::BRITE::FORMAT_NAME, Bio::KEGG::BRITE)
