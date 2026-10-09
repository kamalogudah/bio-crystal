require "./control"
require "./report"
require "./rates"
require "./runner"

module Bio::PAML
  # Runs PAML's codeml (codon and amino acid models) and parses its report.
  #
  # ```
  # codeml = Bio::PAML::Codeml.new({"NSsites" => [0, 3], "seqtype" => 1})
  # report = codeml.query(alignment, tree) # a Bio::Alignment of codons and a Bio::Tree
  # report.models.map(&.name)              # => ["M0", "M3"]
  # report.significant                     # => true
  # report.nb_sites.try(&.map(&.position)) # => [5, 11, 13, ...]
  # ```
  #
  # The alignment is written in PAML's sequential format (see
  # `Runner.sequential`), the tree as a tree file without branch lengths
  # (`Runner.tree_file`); either can instead be text written as is. With
  # *aa_rates*, the text of an amino acid substitution matrix (such as
  # `wag.dat`) is written next to them as `aaRatefile`. See `Runner` for how
  # the program runs and fails.
  class Codeml < Runner
    # The defaults BioRuby uses. They differ from codeml's own in `noisy`,
    # `verbose`, `ndata`, and `cleandata`.
    DEFAULTS = Control.new(noisy: 0, verbose: 1, runmode: 0, seqtype: 2, CodonFreq: 2, ndata: 1,
      clock: 0, aaDist: 0, aaRatefile: "wag.dat", model: 2, NSsites: 0, icode: 0, Mgene: 0,
      fix_kappa: 0, kappa: 2, fix_omega: 0, omega: 0.4, fix_alpha: 0, alpha: 0.0, Malpha: 0,
      ncatG: 3, fix_rho: 1, rho: 0.0, getSE: 0, RateAncestor: 0, Small_Diff: 0.5e-6, cleandata: 1,
      fix_blength: 0, method: 0)

    # BioRuby's name for `Bio::PAML::Rates`.
    alias Rates = PAML::Rates

    # BioRuby's name for `Bio::PAML::Model`.
    alias Model = PAML::Model

    def program : String
      "codeml"
    end

    def defaults : Control
      DEFAULTS
    end

    # Runs codeml on *alignment* and *tree* and parses its report. See
    # `Codeml`.
    def query(alignment : Alignment | String, tree : Bio::Tree | String? = nil, aa_rates : String? = nil) : Report
      extra = aa_rates ? {"aaRatefile" => aa_rates} : {} of String => String
      Report.new(query_by_string(Runner.sequential_text(alignment), Runner.tree_text(tree), extra: extra).output)
    end

    # A codeml report (`outfile`): codon models (CODONML) or amino acid
    # models (AAML), with one `Model` per site model run (`NSsites = 0 3`
    # gives two) or a single model.
    #
    # ```
    # report = Bio::PAML::Codeml::Report.new(File.read("results.txt"))
    # report.descr # => "M0-3"
    # m0, m3 = report.models
    # m0.omega                    # => 0.53444
    # m3.classes.map(&.rate)      # => [0.0, 0.22731, 2.88842]
    # report.nb_sites.not_nil![0] # => PositiveSite(position: 5, aaref: "A", ...)
    # report.significant          # => true
    # ```
    #
    # Each `Model` reads its log likelihood, tree, tree length, kappa,
    # omega, alpha, site classes and gamma categories, `Parameters in M7`
    # and `M8` values, branch table, and its empirical Bayes tables. Reports
    # of PAML 4.0 to 4.10 are read; a model that fits several trees gives
    # the values of its first, and a run over several data sets (`ndata`)
    # only those of the first.
    #
    # Raises `Bio::ParseError` (format `PAML codeml`) for a report without
    # a model, a model without its `lnL` line, or a malformed number, site
    # class, branch, or site row.
    class Report < PAML::Report
      # :nodoc:
      def self.format_name : String
        "PAML codeml"
      end

      # The number of codons (`ls =`) of a codon model report, or `nil` for
      # amino acids.
      def num_codons : Int32?
        @num_sites unless @program == "AAML"
      end

      # A short name for the models, as `"M0-3"` (BioRuby's `descr`).
      def descr : String
        case @models.size
        when 0 then "No model"
        when 1 then @models[0].name || "No model"
        else        "#{@models[0].name}-#{@models[1].number}"
        end
      end

      # The naive empirical Bayes sites of the last model that has them
      # (BioRuby's `nb_sites`), or `nil`.
      def nb_sites : PositiveSites?
        @models.reverse_each { |model| model.neb_sites.try { |sites| return sites } }
      end

      # The Bayes empirical Bayes sites of the last model that has them
      # (BioRuby's `sites`), or `nil`.
      def sites : PositiveSites?
        @models.reverse_each { |model| model.beb_sites.try { |sites| return sites } }
      end

      # The text from the first empirical Bayes table to the end, or `nil`.
      def footer : String?
        @models.last.text.split("\n").index(&.includes?("Empirical Bayes")).try do |index|
          @models.last.text.split("\n")[index..].join('\n')
        end
      end

      # Twice the log likelihood difference of the second model over the
      # first, the likelihood ratio test statistic. `nil` unless the report
      # has two models.
      def likelihood_ratio : Float64?
        2 * (@models[1].lnl - @models[0].lnl) if @models.size == 2
      end

      # Whether the second model fits significantly better than the first at
      # the 1% level, for the nested pairs M0 and M3 (chi-square, 4 degrees of
      # freedom, critical value 13.2767), M1a and M2a, and M7 and M8 (2
      # degrees of freedom, 9.2103). `nil` for other pairs and unless the
      # report has two models; compare `#likelihood_ratio` with your own
      # critical value then.
      def significant : Bool?
        ratio = likelihood_ratio || return
        case {@models[0].number, @models[1].number}
        when {0, 3}         then ratio > 13.2767
        when {1, 2}, {7, 8} then ratio > 9.2103
        end
      end
    end
  end
end
