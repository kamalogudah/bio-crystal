require "./alignment/factory"

module Bio
  # Runs ProbCons and reads its aligned FASTA output.
  #
  # ```
  # Bio::Probcons.new(["-c", "2"]).align(sequences)
  # ```
  #
  # The command is `probcons`, the caller's options, and the input file;
  # ProbCons writes FASTA to standard output. `-clustalw` (Clustal output)
  # and `-a`/`-pre`/`-t`/`-annot` options that write or read other files
  # are reserved. See `Bio::Alignment::Factory`.
  class Probcons < Alignment::Factory
    RESERVED_OPTIONS = %w[-clustalw -pre --pretraining -t --train -e --emissions -annot --annot -p --paramfile]

    def default_program : String
      "probcons"
    end

    def output_format : Output
      Output::Fasta
    end

    def writes_output_file? : Bool
      false
    end

    def reserved?(option : String) : Bool
      RESERVED_OPTIONS.includes?(option)
    end

    def arguments(input : String, output : String) : Array(String)
      @options + [input]
    end
  end
end
