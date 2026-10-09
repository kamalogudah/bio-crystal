require "../errors"
require "../io/report_text"
require "../tree"
require "../db/newick"

module Bio::PAML
  # One rate class of a discrete or gamma model: its proportion and its rate
  # (codeml's `p:` and `w:` rows for dN/dS site classes, or the `freq:` and
  # `rate:` rows of a discrete gamma).
  record RateClass, proportion : Float64, rate : Float64 do
    # Alias of `proportion` (BioRuby's `:p`).
    def p : Float64
      proportion
    end

    # Alias of `rate` (BioRuby's `:w` for site classes).
    def w : Float64
      rate
    end
  end

  # One row of codeml's "dN & dS for each branch" table.
  record Branch, branch : String, t : Float64, n : Float64, s : Float64, omega : Float64,
    dn : Float64, ds : Float64, n_dn : Float64, s_ds : Float64

  # The results of one model fitted to one tree: a `Model N:` section of a
  # codeml report with several site models, or the single `TREE #` section of
  # a codeml, aaml, or baseml report.
  #
  # Values a report does not print are `nil`, never a default: `kappa` of an
  # amino acid model, `alpha` without a gamma model, `omega` of site-class
  # models (which print `classes` instead).
  class Model
    # The model number of a `Model N:` heading (the `NSsites` value), or
    # `nil` for a report with a single model and no heading.
    getter number : Int32?

    # The heading's text after the number, as `"discrete (3 categories)"`.
    getter description : String?

    # Log likelihood, from `lnL(ntime: 9 np: 11): -1198.067136`.
    getter lnl : Float64

    # Branch lengths estimated (`ntime`) and parameters in all (`np`).
    getter ntime : Int32
    getter np : Int32

    # Sum of branch lengths (`tree length =`).
    getter tree_length : Float64?

    # The fitted tree with species names and branch lengths, as written in
    # the report: `((alpha: 0.128, beta: 0.128): 0.057, gamma: 0.213);`.
    getter tree_newick : String?

    # Transition/transversion ratio (`kappa (ts/tv) =`).
    getter kappa : Float64?

    # dN/dS of a one-ratio model (`omega (dN/dS) =`).
    getter omega : Float64?

    # Gamma shape parameter (`alpha (gamma, K = 8) =`).
    getter alpha : Float64?

    # dN/dS site classes (`p:` and `w:` after "dN/dS (w) for site classes"),
    # empty unless the model has them.
    getter classes : Array(RateClass)

    # Discrete gamma categories (`rate:` and `freq:` after `alpha`), empty
    # without a gamma model.
    getter gamma_categories : Array(RateClass)

    # Named parameters of the `Parameters in M8 (beta&w>1):` block, as
    # `{"p0" => 0.709, "p" => 0.598, "q" => 3.937, "p1" => 0.291, "w" => 2.893}`.
    getter parameters : Hash(String, Float64)

    # The values after a baseml `Parameters (kappa) in the rate matrix` line.
    getter rate_parameters : Array(Float64)

    # Rows of the "dN & dS for each branch" table.
    getter branches : Array(Branch)

    # `tree length for dN:` and `tree length for dS:`.
    getter tree_length_dn : Float64?
    getter tree_length_ds : Float64?

    # Naive and Bayes empirical Bayes positively selected sites, or `nil`
    # when the section does not have that analysis.
    getter neb_sites : PositiveSites?
    getter beb_sites : PositiveSites?

    # The section's text, heading included.
    getter text : String

    # :nodoc:
    def initialize(@number, @description, @lnl, @ntime, @np, @tree_length, @tree_newick, @kappa, @omega,
                   @alpha, @classes, @gamma_categories, @parameters, @rate_parameters, @branches,
                   @tree_length_dn, @tree_length_ds, @neb_sites, @beb_sites, @text)
    end

    # `"M"` and the model number, as `"M3"`, or `nil` without a heading.
    def name : String?
      @number.try { |number| "M#{number}" }
    end

    # Alias of `number` (BioRuby's `modelnum`).
    def modelnum : Int32?
      @number
    end

    # `tree_newick` parsed as a `Bio::Tree`, or `nil` if the report has no
    # tree.
    def tree : Bio::Tree?
      @tree_newick.try { |newick| Bio::Newick.parse(newick) }
    end

    def to_s(io : IO) : Nil
      io << @text
    end
  end

  # A positively selected site in a codeml empirical Bayes table.
  record PositiveSite, position : Int32, aaref : String, probability : Float64, omega : Float64,
    omega_se : Float64?, significance : Int32 do
    # Alias of `omega`.
    def w : Float64
      omega
    end

    # Alias of `probability`.
    def p : Float64
      probability
    end

    # The one-based codon position as a zero-based `Bio::Span` of one codon
    # in the alignment.
    def span : Bio::Span
      Bio::Span.from_one_based(position, position)
    end

    # `[position, aaref, probability, omega]`, as BioRuby's `to_a`.
    def to_a : Tuple(Int32, String, Float64, Float64)
      {position, aaref, probability, omega}
    end
  end

  # A codeml empirical Bayes table: "Naive Empirical Bayes (NEB)" or "Bayes
  # Empirical Bayes (BEB)". Sites are in the order codeml lists them, by
  # position.
  #
  # Positions are codeml's: one-based, counting codons (or amino acids) of
  # the alignment it analysed, and `aaref` is the residue of the sequence
  # named by `reference`.
  class PositiveSites
    include Indexable(PositiveSite)

    # The analysis, `"Naive Empirical Bayes (NEB)"` or
    # `"Bayes Empirical Bayes (BEB)"`.
    getter descr : String

    # The sequence `aaref` refers to (`amino acids refer to 1st sequence`).
    getter reference : String?

    # The alignment length in codons, for `#graph`.
    getter length : Int32?

    getter sites : Array(PositiveSite)

    # :nodoc:
    def initialize(@descr, @reference, @sites, @length)
    end

    def size : Int32
      @sites.size
    end

    def unsafe_fetch(index : Int) : PositiveSite
      @sites.unsafe_fetch(index)
    end

    # A string with one character per codon: `*` at each listed site and a
    # space elsewhere.
    #
    # ```
    # report.nb_sites.not_nil!.graph[0, 33] # => "                **    *       * *"
    # ```
    def graph : String
      graph { "*" }
    end

    # As `#graph`, with each site's dN/dS truncated to an integer, or `*`
    # when it is over 10.
    def graph_omega : String
      graph { |site| site.omega.abs <= 10.0 ? site.omega.to_i.to_s : "*" }
    end

    # As `#graph`, with each site's reference residue.
    def graph_seq : String
      graph(&.aaref)
    end

    private def graph(& : PositiveSite -> String) : String
      String.build do |io|
        position = 0
        @sites.each do |site|
          io << " " * Math.max(site.position - position - 1, 0) << yield(site)
          position = site.position
        end
        @length.try { |length| io << " " * Math.max(length - position, 0) }
      end
    end
  end

  # A codeml, aaml, or baseml report: its header and one `Model` per model
  # fitted. See `Codeml::Report` and `Baseml::Report`.
  abstract class Report
    # The program line's name: `"CODONML"`, `"AAML"`, or `"BASEML"`.
    getter program : String?

    # The PAML version the program line gives, as `"4.10.10, 29 Jan 2026"`.
    getter version : String?

    # Number of sequences and of sites (`ns =` and `ls =`): codons for codon
    # models, amino acids or nucleotides otherwise.
    getter num_sequences : Int32?
    getter num_sites : Int32?

    # The text before the first model.
    getter header : String = ""

    getter models = [] of Model

    # :nodoc:
    PROGRAM = /\A(CODONML|AAML|BASEML)\s+\(in paml version ([^)]*)\)/

    # :nodoc:
    HEADING = /\A(?:NSsites )?Model (\d+): ?(.*)\z/

    # Parses the report *input*, its text or an `IO` holding it. Raises
    # `Bio::ParseError` if it has no model or a model has no `lnL` line.
    def initialize(input : String | IO)
      report = ReportText.read(input, self.class.format_name)
      headings = (0...report.size).select { |i| HEADING.matches?(report.lines[i]) }
      first = headings.first? || report.find(0, &.starts_with?("TREE #")) ||
              raise report.error("No model or TREE # section")
      @header = report.lines[0, first].join('\n')
      report.lines.first(first).each do |line|
        if !@program && (match = PROGRAM.match(line))
          @program, @version = match[1], match[2]
        end
        if !@num_sequences && (match = line.match(/\bns\s*=\s*(\d+)\s+ls\s*=\s*(\d+)/))
          @num_sequences, @num_sites = match[1].to_i, match[2].to_i
        end
      end
      bounds = headings.empty? ? [first, report.size] : headings + [report.size]
      @models = (0...bounds.size - 1).map { |k| parse_model(report, bounds[k], bounds[k + 1]) }
    end

    # Reads the report file at *path*.
    def self.open(path : Path | String) : self
      File.open(path, "rb") { |file| new(file) }
    end

    # :nodoc:
    def self.format_name : String
      "PAML"
    end

    # Alias of the first model's `Model#lnl`, for reports of one model
    # (BioRuby's `tree_log_likelihood`).
    def tree_log_likelihood : Float64
      @models.first.lnl
    end

    # The first model's `Model#tree_length`.
    def tree_length : Float64?
      @models.first.tree_length
    end

    # The first model's `Model#alpha`.
    def alpha : Float64?
      @models.first.alpha
    end

    # The first model's `Model#tree_newick`.
    def tree : String?
      @models.first.tree_newick
    end

    private def parse_model(report : ReportText, start : Int32, stop : Int32) : Model
      ModelParser.new(report, start, stop, @num_sites).parse
    end
  end

  # Reads one model section, lines *start* to *stop* of a report.
  private class ModelParser
    # Values given on one line, by name.
    SCALARS = {
      "tree_length"    => /\Atree length =\s*(\S+)/,
      "kappa"          => /\Akappa \(ts\/tv\)\s*=\s*(\S+)/,
      "omega"          => /\Aomega \(dN\/dS\)\s*=\s*(\S+)/,
      "tree_length_dn" => /\Atree length for dN:\s*(\S+)/,
      "tree_length_ds" => /\Atree length for dS:\s*(\S+)/,
    }

    @lines : Array(String)
    @scalars = {} of String => Float64
    @alpha : Float64? = nil
    @classes = [] of RateClass
    @gamma = [] of RateClass
    @parameters = {} of String => Float64
    @rate_parameters = [] of Float64
    @branches = [] of Branch
    @neb : PositiveSites? = nil
    @beb : PositiveSites? = nil

    def initialize(@report : ReportText, @start : Int32, stop : Int32, @length : Int32?)
      @lines = report.lines[start...stop]
    end

    def parse : Model
      number = description = nil
      if match = Report::HEADING.match(@lines.first)
        number, description = match[1].to_i, match[2].strip
      end
      lnl_index = @lines.index(&.starts_with?("lnL(")) || raise @report.error("Model has no lnL line", @start)
      match = @lines[lnl_index].match(/\AlnL\(ntime:\s*(\d+)\s+np:\s*(\d+)\):\s*(\S+)/) ||
              raise error("Invalid lnL line", lnl_index)
      lnl = @report.float(match[3], "log likelihood", @start + lnl_index)
      body = @lines.index { |line| bayes?(line) } || @lines.size
      read_body(lnl_index + 1, body)
      read_bayes(body)
      Model.new(number, description, lnl, match[1].to_i, match[2].to_i, @scalars["tree_length"]?,
        tree(lnl_index, body), @scalars["kappa"]?, @scalars["omega"]?, @alpha, @classes, @gamma, @parameters,
        @rate_parameters, @branches, @scalars["tree_length_dn"]?, @scalars["tree_length_ds"]?, @neb, @beb,
        @lines.join('\n'))
    end

    private def bayes?(line : String) : Bool
      line.starts_with?("Naive Empirical Bayes") || line.starts_with?("Bayes Empirical Bayes")
    end

    private def error(message : String, index : Int32) : ParseError
      @report.error(message, @start + index)
    end

    private def float(text : String, what : String, index : Int32) : Float64
      @report.float(text, what, @start + index)
    end

    # The last tree line before "Detailed output": the one with names.
    private def tree(lnl_index : Int32, body : Int32) : String?
      detailed = @lines.index(&.starts_with?("Detailed output identifying parameters")) || body
      @lines[(lnl_index + 1)...detailed].map(&.strip).reverse!.find { |line| line.starts_with?('(') && line.ends_with?(';') }
    end

    private def read_body(index : Int32, body : Int32) : Nil
      while index < body
        line = @lines[index]
        SCALARS.each do |name, pattern|
          pattern.match(line).try { |match| @scalars[name] = float(match[1], name.tr("_", " "), index) }
        end
        index = read_block(line, index, body)
      end
    end

    # Reads the block that starts at *index*, if any; returns the index of
    # the next line to read.
    private def read_block(line : String, index : Int32, body : Int32) : Int32
      case line
      when /\Aalpha \(gamma, K\s*=\s*\d+\)\s*=\s*(\S+)/
        @alpha = float($1, "alpha", index)
        @gamma = rate_rows(index + 1, "freq:", "rate:")
      when /for site classes \(K=\d+\)/
        @classes = rate_rows(index + 1, "p:", "w:")
      when /\AParameters in M\d/
        return read_parameters(index + 1, body)
      when /\AParameters \(.*\) in the rate matrix/
        index = skip_blank(index + 1, body)
        @rate_parameters = @lines[index].split.map { |word| float(word, "rate parameter", index) } if index < body
      when /\A\s*branch\s+t\s+N\s+S\s+dN\/dS/
        return read_branches(skip_blank(index + 1, body), body)
      end
      index + 1
    end

    private def skip_blank(index : Int32, stop : Int32 = @lines.size) : Int32
      while index < stop && @lines[index].blank?
        index += 1
      end
      index
    end

    private def read_parameters(index : Int32, body : Int32) : Int32
      while index < body && !@lines[index].blank?
        @lines[index].scan(/\(?(\w+)\s*=\s*([^\s)]+)\)?/) do |pair|
          @parameters[pair[1]] = float(pair[2], "parameter #{pair[1]}", index)
        end
        index += 1
      end
      index
    end

    private def read_branches(index : Int32, body : Int32) : Int32
      while index < body && !@lines[index].blank?
        fields = @lines[index].split
        raise error("Invalid branch row", index) unless fields.size == 9
        values = fields[1..].map { |field| float(field, "branch value", index) }
        @branches << Branch.new(fields[0], *Tuple(Float64, Float64, Float64, Float64, Float64, Float64, Float64, Float64).from(values))
        index += 1
      end
      index
    end

    # Reads the two rows starting with *first* and *second* (proportions
    # and rates) at or after *index*, before the next blank line.
    private def rate_rows(index : Int32, first : String, second : String) : Array(RateClass)
      index = skip_blank(index)
      rows = {} of String => Array(Float64)
      while index < @lines.size && !@lines[index].blank?
        label, _, rest = @lines[index].partition(' ')
        rows[label] = rest.split.map { |word| float(word, label.rchop(':'), index) } if label.in?(first, second)
        index += 1
      end
      proportions = rows[first]? || raise error("Missing #{first} row", index - 1)
      rates = rows[second]? || raise error("Missing #{second} row", index - 1)
      raise error("#{first} and #{second} rows differ in length", index - 1) if proportions.size != rates.size
      proportions.zip(rates).map { |proportion, rate| RateClass.new(proportion, rate) }
    end

    private def read_bayes(index : Int32) : Nil
      while index < @lines.size
        line = @lines[index]
        if line.starts_with?("Naive Empirical Bayes")
          @neb, index = positive_sites(index, "Naive Empirical Bayes (NEB)")
        elsif line.starts_with?("Bayes Empirical Bayes")
          @beb, index = positive_sites(index, "Bayes Empirical Bayes (BEB)")
        else
          index += 1
        end
      end
    end

    # Reads an empirical Bayes table starting at its heading *index*.
    # Returns the table and the index after it.
    private def positive_sites(index : Int32, descr : String) : {PositiveSites, Int32}
      reference = nil
      index += 1
      while index < @lines.size && !@lines[index].includes?("Pr(w>1)")
        return {PositiveSites.new(descr, reference, [] of PositiveSite, @length), index} if @lines[index].includes?("Empirical Bayes")
        @lines[index].match(/refer to 1st sequence:\s*(.*?)\)?\s*\z/).try { |match| reference = match[1] }
        index += 1
      end
      index = skip_blank(index + 1)
      sites = [] of PositiveSite
      while index < @lines.size && !@lines[index].blank?
        sites << positive_site(index)
        index += 1
      end
      {PositiveSites.new(descr, reference, sites, @length), index}
    end

    private def positive_site(index : Int32) : PositiveSite
      match = @lines[index].match(/\A\s*(\d+)\s+(\S)\s+(\S+?)(\**)\s+(\S+)(?:\s+\+-\s+(\S+))?\s*\z/) ||
              raise error("Invalid site row", index)
      standard_error = match[6]?.try { |text| float(text, "standard error", index) }
      PositiveSite.new(match[1].to_i, match[2], float(match[3], "probability", index), float(match[5], "omega", index),
        standard_error, match[4].size)
    end
  end
end
