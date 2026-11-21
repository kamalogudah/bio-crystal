require "./alignment/factory"

module Bio
  # Runs T-Coffee and reads its ClustalW output.
  #
  # ```
  # Bio::Tcoffee.new(["-mode=quickaln"]).align(sequences)
  # ```
  #
  # The command is `t_coffee <input> -output=clustalw_aln
  # -outfile=<output> -newtree=<tree> -quiet=stdout` and the caller's
  # options in T-Coffee's `-name=value` form. Options that name files or
  # the output format are reserved. See `Bio::Alignment::Factory`.
  class Tcoffee < Alignment::Factory
    RESERVED_OPTIONS = %w[-infile -in -seq -output -outfile -newtree -usetree -run_name -quiet]

    def default_program : String
      "t_coffee"
    end

    def output_format : Output
      Output::Clustal
    end

    def writes_output_file? : Bool
      true
    end

    def reserved?(option : String) : Bool
      Alignment::Factory.named?(option, RESERVED_OPTIONS)
    end

    def arguments(input : String, output : String) : Array(String)
      tree = File.join(File.dirname(output), "output.dnd")
      [input, "-output=clustalw_aln", "-outfile=#{output}", "-newtree=#{tree}", "-quiet=stdout"] + @options
    end
  end
end
