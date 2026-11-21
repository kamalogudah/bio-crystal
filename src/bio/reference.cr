require "uri"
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
  # `Reference` is immutable. Field values are kept as the record writes them.
  #
  # ## Citation formats
  #
  # `#format` and the method of each `Style` write the reference as a citation
  # in the layouts of BioRuby's `Bio::Reference`:
  #
  # ```
  # ref.nar
  # # => "Hoge, J.P. and Fuga, F.B. (2001) Title of the study. Theor. J. Hoge, 12, 123-145."
  # ref.format(:nature) == ref.nature # => true
  # ```
  #
  # Each method's documentation lists the fields it writes; the others are
  # left out. A missing field is written as an empty string, as BioRuby
  # writes its `""` defaults, except where noted. Every field is written with
  # each run of whitespace, line breaks, and control characters as one space,
  # and without leading or trailing spaces, so a field cannot break a
  # line-based format (an EndNote tag line, a BibTeX field); blank authors
  # are left out. `#bibtex` and `#bibitem` also escape LaTeX, and `#bibtex`
  # rejects keys and field names BibTeX cannot read.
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

    # A citation layout for `#format`. Each style has a method of the same
    # name (`Style::GenomeBiol` is `#genome_biol`), which may take options.
    enum Style
      General
      Endnote
      Bibitem
      Bibtex
      Nature
      Science
      GenomeBiol
      GenomeRes
      Nar
      Current
      Trends
      Cell
    end

    # The BibTeX fields `#bibtex` writes, in order, before any others.
    BIBTEX_FIELDS = {"author", "title", "journal", "year", "volume", "number", "pages", "url", "doi"}

    # Returns the reference formatted in *style*, with that style's default
    # options.
    def format(style : Style = Style::General) : String
      case style
      in .general?     then general
      in .endnote?     then endnote
      in .bibitem?     then bibitem
      in .bibtex?      then bibtex
      in .nature?      then nature
      in .science?     then science
      in .genome_biol? then genome_biol
      in .genome_res?  then genome_res
      in .nar?         then nar
      in .current?     then current
      in .trends?      then trends
      in .cell?        then cell
      end
    end

    # `Authors (year). "title" journal volume:pages.`, with the authors
    # joined by `, `.
    def general : String
      %(#{author_names.join(", ")} (#{year}). "#{text(title)}" #{text(journal)} #{text(volume)}:#{text(pages)}.)
    end

    # The EndNote tagged format, one tag per line without a final line break:
    # `%0 Journal Article`, then `%A` for each author, `%D` year, `%T` title,
    # `%J` journal, `%V` volume, `%N` issue, `%P` pages, `%M` PubMed ID, `%R`
    # DOI, `%U` the `url` (or else `#pubmed_url`), `%X` abstract, `%K` for each
    # MeSH term, and `%+` the affiliations joined by a space. Missing and
    # blank fields have no line.
    def endnote : String
      lines = ["%0 Journal Article"]
      author_names.each { |author| lines << "%A #{author}" }
      {"%D" => year.to_s, "%T" => title, "%J" => journal, "%V" => volume, "%N" => issue,
       "%P" => pages, "%M" => pubmed, "%R" => doi, "%U" => link, "%X" => @abstract}.each do |tag, value|
        value = text(value)
        lines << "#{tag} #{value}" unless value.empty?
      end
      mesh.each do |term|
        term = text(term)
        lines << "%K #{term}" unless term.empty?
      end
      affiliation = affiliations.map { |name| text(name) }.reject(&.empty?).join(' ')
      lines << "%+ #{affiliation}" unless affiliation.empty?
      lines.join('\n')
    end

    # A LaTeX `\bibitem` with the *key* (default `PMID:` and the PubMed ID),
    # the authors joined by `, `, the title, and
    # `{\em journal}, volume(issue):pages, year.`, on four lines. Text is
    # LaTeX-escaped and a page range is joined by `--`.
    #
    # Raises `ArgumentError` if *key* is empty or has whitespace or one of
    # `,{}()"#%'=\~`.
    def bibitem(key : String? = nil) : String
      key = check_key(key || default_key)
      String.build do |io|
        io << "\\bibitem{" << key << "}\n"
        io << author_names.map { |author| latex(author) }.join(", ") << '\n'
        io << latex(text(title)) << ",\n"
        io << "{\\em " << latex(text(journal)) << "}, " << latex(text(volume)) << '(' << latex(text(issue))
        io << "):" << latex(page_range) << ", " << year << '.'
      end
    end

    # A BibTeX entry of *entry_type* with the *key* (default `PMID:` and the
    # PubMed ID), ending in a line break. It has the `BIBTEX_FIELDS` the
    # reference has: `author` (joined by ` and `), `title`, `journal`, `year`,
    # `volume`, `number` (the issue), `pages` (a range joined by `--`), `url`
    # (the `url`, or else `#pubmed_url`), and `doi`. Missing and blank fields
    # are left out.
    #
    # *fields* adds fields or replaces the values of these, and *omit* leaves
    # fields out; field names are case-insensitive and written in lower case.
    # The added fields follow the `BIBTEX_FIELDS`, sorted by name.
    #
    # ```
    # ref.bibtex("inproceedings", "Hoge2001", fields: {"booktitle" => "Theor. J. Hoge"},
    #   omit: {"journal", "url"})
    # ```
    #
    # Values are LaTeX-escaped (`&` as `\&`, `{` as `\textbraceleft{}`, ...),
    # so braces always balance, and an author whose name contains the word
    # `and` is put in braces so that BibTeX does not split it. `url` and `doi`
    # are written as they are, as BibTeX tools read them verbatim, except that
    # braces, backslashes, whitespace, and control characters are
    # percent-encoded.
    #
    # Raises `ArgumentError` for an *entry_type* or field name that is not a
    # letter followed by letters, digits, `_`, or `-`, and for a key as for
    # `#bibitem`.
    def bibtex(entry_type : String = "article", key : String? = nil, *,
               fields : Hash(String, String) = {} of String => String,
               omit : Enumerable(String) = [] of String) : String
      check_bibtex_name(entry_type, "entry type")
      key = check_key(key || default_key)
      values = {} of String => String
      authors = author_names.map { |author| bibtex_author(author) }
      values["author"] = authors.join(" and ") unless authors.empty?
      {"title" => title, "journal" => journal, "year" => year.to_s, "volume" => volume,
       "number" => issue}.each do |name, value|
        value = text(value)
        values[name] = latex(value) unless value.empty?
      end
      range = page_range
      values["pages"] = latex(range) unless range.empty?
      {"url" => link, "doi" => doi}.each do |name, value|
        value = value.try(&.strip) || ""
        values[name] = verbatim(value) unless value.empty?
      end
      fields.each do |name, value|
        name = check_bibtex_name(name, "field name").downcase
        values[name] = {"url", "doi"}.includes?(name) ? verbatim(value.strip) : latex(text(value))
      end
      omit.each { |name| values.delete(name.downcase) }

      names = BIBTEX_FIELDS.select { |name| values.has_key?(name) } + (values.keys - BIBTEX_FIELDS.to_a).sort
      String.build do |io|
        io << '@' << entry_type << '{' << key << ",\n"
        names.each { |name| io << "  " << name.ljust(12) << " = {" << values[name] << "},\n" }
        io << "}\n"
      end
    end

    # The Nature style: `A & B title journal volume, pages (year).`, with
    # every author but the last joined by `, `.
    #
    # With *short*, the title is left out and the authors are the first
    # author and `et al.` for more than four.
    def nature(short : Bool = false) : String
      if short
        authors = author_names.size > 4 ? "#{author_names[0]} et al." : authors_join(" & ")
        "#{authors} #{text(journal)} #{text(volume)}, #{text(pages)} (#{year})."
      else
        "#{authors_join(" & ")} #{text(title)} #{text(journal)} #{text(volume)}, #{text(pages)} (#{year})."
      end
    end

    # The Science style: `I. Last, I. Last, journal volume first-page (year).`
    # Each author `Last, I.` is turned round to `I. Last`; more than four are
    # the first author and `et al.`. The title is left out.
    def science : String
      names = author_names
      authors = names.size > 4 ? "#{given_first(names[0])} et al." : names.map { |name| given_first(name) }.join(", ")
      "#{authors}, #{text(journal)} #{text(volume)} #{text(pages).partition('-')[0]} (#{year})."
    end

    # The Genome Biology style: `Last I, Last I: title journal year,
    # volume:pages.`, without commas or full stops in the authors and journal.
    def genome_biol : String
      authors = author_names.map(&.delete(",.")).join(", ")
      "#{authors}: #{text(title)} #{text(journal).delete(",.")} #{year}, #{text(volume)}:#{text(pages)}."
    end

    # The Current Biology style, the same as `#genome_biol`.
    def current : String
      genome_biol
    end

    # The Genome Research style, on two lines: `A and B year.` and
    # `  title journal volume: pages.`
    def genome_res : String
      "#{authors_join(" and ")} #{year}.\n  #{text(title)} #{text(journal)} #{text(volume)}: #{text(pages)}."
    end

    # The Nucleic Acids Research style:
    # `A and B (year) title journal, volume, pages.`
    def nar : String
      "#{authors_join(" and ")} (#{year}) #{text(title)} #{text(journal)}, #{text(volume)}, #{text(pages)}."
    end

    # The Cell style: `A and B (year). title journal volume, pages.`
    def cell : String
      "#{authors_join(" and ")} (#{year}). #{text(title)} #{text(journal)} #{text(volume)}, #{text(pages)}."
    end

    # The Trends style: `A and B (year) title journal volume, pages`, with
    # the first author and `et al.` for more than two. It has no final full
    # stop, as in BioRuby.
    def trends : String
      names = author_names
      authors = names.size > 2 ? "#{names[0]} et al." : authors_join(" and ")
      "#{authors} (#{year}) #{text(title)} #{text(journal)} #{text(volume)}, #{text(pages)}"
    end

    # The PubMed page of the reference, or `nil` without a PubMed ID.
    #
    # ```
    # Bio::Reference.new(pubmed: "12345678").pubmed_url # => "https://pubmed.ncbi.nlm.nih.gov/12345678/"
    # ```
    def pubmed_url : String?
      id = text(pubmed)
      "https://pubmed.ncbi.nlm.nih.gov/#{URI.encode_path_segment(id)}/" unless id.empty?
    end

    # Whitespace, line breaks, and control characters.
    private SPACES = /[\s\p{Cc}\p{Z}]+/

    # Characters `#bibitem` and `#bibtex` reject in a key.
    private BAD_KEY = /[\s\p{Cc}\p{Z},{}()"#%'=\\~]/

    # A BibTeX entry type or field name.
    private BIBTEX_NAME = /\A[A-Za-z][A-Za-z0-9_-]*\z/

    # The LaTeX for each character that is special to LaTeX or BibTeX.
    private LATEX = {
      '\\' => "\\textbackslash{}", '{' => "\\textbraceleft{}", '}' => "\\textbraceright{}",
      '&' => "\\&", '%' => "\\%", '$' => "\\$", '#' => "\\#", '_' => "\\_",
      '~' => "\\textasciitilde{}", '^' => "\\textasciicircum{}",
    }

    # *value* on one line, as every format writes a field.
    private def text(value) : String
      value ? value.to_s.gsub(SPACES, ' ').strip : ""
    end

    private def author_names : Array(String)
      authors.map { |author| text(author) }.reject(&.empty?)
    end

    # The `url`, or else the `#pubmed_url`.
    private def link : String?
      url.try { |value| value unless value.blank? } || pubmed_url
    end

    private def default_key : String
      "PMID:#{text(pubmed)}"
    end

    # The pages with a range joined by `--`.
    private def page_range : String
      text(pages).sub(/\s*(?:-+|\x{2013})\s*/, "--")
    end

    # Every author but the last joined by `, `, then *conjunction* and the
    # last.
    private def authors_join(conjunction : String) : String
      names = author_names
      return names.first? || "" if names.size < 2
      "#{names[0...-1].join(", ")}#{conjunction}#{names.last}"
    end

    # `Last, I.` as `I. Last`.
    private def given_first(name : String) : String
      surname, comma, given = name.partition(',')
      given = given.strip
      comma.empty? || given.empty? ? surname.strip : "#{given} #{surname.strip}"
    end

    private def latex(value : String) : String
      value.gsub(LATEX)
    end

    # *value* with the characters that break a BibTeX value percent-encoded.
    private def verbatim(value : String) : String
      value.gsub(/[{}\\\s\p{Cc}\p{Z}]/) do |char|
        String.build { |io| char.each_byte { |byte| io << '%' << byte.to_s(16, upcase: true).rjust(2, '0') } }
      end
    end

    private def bibtex_author(name : String) : String
      name = latex(name)
      name =~ /(?:\A|\s)and(?:\s|\z)/i ? "{#{name}}" : name
    end

    private def check_key(key : String) : String
      if key.empty? || key =~ BAD_KEY
        raise ArgumentError.new("Invalid citation key #{key.inspect}: it must be non-empty, without whitespace or any of ,{}()\"#%'=\\~")
      end
      key
    end

    private def check_bibtex_name(name : String, what : String) : String
      unless name =~ BIBTEX_NAME
        raise ArgumentError.new("Invalid BibTeX #{what} #{name.inspect}: it must be a letter followed by letters, digits, '_', or '-'")
      end
      name
    end
  end
end
