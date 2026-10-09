require "./control"
require "./report"
require "./rates"
require "./runner"

module Bio::PAML
  # Runs PAML's baseml (nucleotide models) and parses its report.
  #
  # ```
  # baseml = Bio::PAML::Baseml.new({"model" => 4, "fix_alpha" => 0, "alpha" => 0.5})
  # report = baseml.query(alignment, tree)
  # report.lnl                           # => -1781.106694
  # report.kappa                         # => 3.07499
  # baseml.result.try(&.files["rates"]?) # per-site rates when RateAncestor = 1
  # ```
  #
  # See `Codeml` for how the alignment and tree are written and `Runner`
  # for how the program runs.
  class Baseml < Runner
    # The defaults BioRuby uses.
    DEFAULTS = Control.new(noisy: 0, verbose: 1, runmode: 0, model: 5, Mgene: 0, ndata: 1, clock: 0,
      fix_kappa: 0, kappa: 2.5, fix_alpha: 1, alpha: 0.0, Malpha: 0, ncatG: 5, fix_rho: 1, rho: 0.0,
      nparK: 0, nhomo: 0, getSE: 0, RateAncestor: 0, Small_Diff: 1e-6, cleandata: 1, fix_blength: 0,
      method: 0)

    def program : String
      "baseml"
    end

    def defaults : Control
      DEFAULTS
    end

    # Runs baseml on *alignment* and *tree* and parses its report.
    def query(alignment : Alignment | String, tree : Bio::Tree | String? = nil) : Report
      Report.new(query_by_string(Runner.sequential_text(alignment), Runner.tree_text(tree)).output)
    end

    # A baseml report (`outfile`). Its `Model` holds the log likelihood,
    # tree, tree length, alpha and gamma categories, and the values of the
    # rate matrix line (`Model#rate_parameters`).
    #
    # ```
    # report = Bio::PAML::Baseml::Report.new(File.read("baseml.txt"))
    # report.program # => "BASEML"
    # report.lnl     # => -1781.106694
    # report.kappa   # => 3.07499 (HKY85)
    # report.alpha   # => 0.60281
    # ```
    #
    # Raises `Bio::ParseError` (format `PAML baseml`) as `Codeml::Report`
    # does.
    class Report < PAML::Report
      # :nodoc:
      def self.format_name : String
        "PAML baseml"
      end

      # The first model's log likelihood.
      def lnl : Float64
        @models.first.lnl
      end

      # The first value of the rate matrix line, which is kappa for K80,
      # F84, HKY85, and T92; `nil` if the model has none.
      def kappa : Float64?
        @models.first.rate_parameters.first?
      end

      # The first model's `Model#rate_parameters`.
      def rate_parameters : Array(Float64)
        @models.first.rate_parameters
      end
    end
  end
end
