require "./read_only"

module Bio
  # A bibliographic reference cited by a sequence record, such as a GenBank
  # `REFERENCE` block or EMBL `RN`-`RL` lines.
  #
  # ```
  # ref = Bio::Reference.new(authors: ["Hoge, J.P.", "Fuga, F.B."],
  #   title: "Title of the study.", journal: "Theor. J. Hoge", volume: "12",
  #   pages: "123-145", year: 2001, pubmed: "12345678")
  # ref.authors.first # => "Hoge, J.P."
  # ref.year          # => 2001
  # ref.doi           # => nil
  # ```
  #
  # Every field is optional: `nil`, or an empty read-only `Slice` for lists. A
  # `Reference` is immutable. Field values are kept as the record writes them;
  # citation formatters (BibTeX, EndNote, NAR, ...) come later.
  class Reference
    # Author names in citation order, as written (`"Hoge, J.P."`).
    getter authors : Slice(String)
    getter title : String?
    getter journal : String?
    getter volume : String?
    getter issue : String?
    # Page range as written, for example `"123-145"`.
    getter pages : String?
    getter year : Int32?
    # PubMed ID.
    getter pubmed : String?
    # MEDLINE UI.
    getter medline : String?
    getter doi : String?
    getter abstract : String?
    getter url : String?
    # MeSH terms.
    getter mesh : Slice(String)
    getter affiliations : Slice(String)
    # The reference number within the record (GenBank/EMBL `RN`).
    getter embl_gb_record_number : Int32?
    # The bases the reference covers, as written (`"1-1500"`).
    getter sequence_position : String?
    getter comments : Slice(String)

    def initialize(*, authors : Enumerable(String) = Slice(String).empty,
                   @title : String? = nil, @journal : String? = nil, @volume : String? = nil,
                   @issue : String? = nil, @pages : String? = nil, @year : Int32? = nil,
                   @pubmed : String? = nil, @medline : String? = nil, @doi : String? = nil,
                   @abstract : String? = nil, @url : String? = nil,
                   mesh : Enumerable(String) = Slice(String).empty,
                   affiliations : Enumerable(String) = Slice(String).empty,
                   @embl_gb_record_number : Int32? = nil, @sequence_position : String? = nil,
                   comments : Enumerable(String) = Slice(String).empty)
      @authors = Bio.read_only(authors)
      @mesh = Bio.read_only(mesh)
      @affiliations = Bio.read_only(affiliations)
      @comments = Bio.read_only(comments)
    end

    def_equals_and_hash @authors, @title, @journal, @volume, @issue, @pages, @year, @pubmed,
      @medline, @doi, @abstract, @url, @mesh, @affiliations, @embl_gb_record_number,
      @sequence_position, @comments
  end
end
