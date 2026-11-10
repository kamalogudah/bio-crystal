require "./alignment/factory"

module Bio
  # Runs MUSCLE and reads its aligned FASTA output.
  #
  # ```
  # Bio::Muscle.new.align(sequences)                                   # MUSCLE 5: -align in -output out
  # Bio::Muscle.new(["-maxiters", "2"], legacy: true).align(sequences) # MUSCLE 3: -in, -out
  # ```
  #
  # MUSCLE 5 is run as `muscle -align <input> -output <output>` and MUSCLE
  # 3 (*legacy*, as BioRuby ran it) as `muscle -quiet -in <input> -out
  # <output>`, each followed by the caller's options; both write FASTA to
  # the output file. Options that name files or another output format are
  # reserved. See `Bio::Alignment::Factory`.
  class Muscle < Alignment::Factory
    RESERVED_OPTIONS = %w[-in -out -align -output -super5 -clw -clwstrict -clwout -clwstrictout -msf -msfout
      -html -htmlout -phyi -phyiout -phys -physout -fastaout -profile -in1 -in2]

    # Returns `true` for the MUSCLE 3 command line.
    getter? legacy : Bool

    def initialize(options : Enumerable(String) = [] of String, *, @legacy : Bool = false,
                   executable : String? = nil, env : Process::Env = nil, timeout : Time::Span? = nil,
                   alphabet : Alignment::Alphabet? = nil)
      super(options, executable: executable, env: env, timeout: timeout, alphabet: alphabet)
    end

    def default_program : String
      "muscle"
    end

    def output_format : Output
      Output::Fasta
    end

    def writes_output_file? : Bool
      true
    end

    def reserved?(option : String) : Bool
      RESERVED_OPTIONS.includes?(option)
    end

    def arguments(input : String, output : String) : Array(String)
      if @legacy
        ["-quiet", "-in", input, "-out", output] + @options
      else
        ["-align", input, "-output", output] + @options
      end
    end
  end
end
