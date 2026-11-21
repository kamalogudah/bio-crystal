require "./alignment/factory"

module Bio
  # Runs MAFFT and reads its aligned FASTA output.
  #
  # ```
  # Bio::MAFFT.new(["--auto"]).align(sequences)
  # Bio::MAFFT::Report.new(File.read("aligned.fa")).alignment
  # ```
  #
  # The command is `mafft`, the caller's options, and the input file;
  # MAFFT writes FASTA to standard output. Options that change the output
  # format (`--clustalout`, `--phylipout`) are reserved. See
  # `Bio::Alignment::Factory`.
  #
  # ## Differences from BioRuby
  #
  # `Bio::MAFFT.new(program, options)` takes the options array and an
  # *executable*; the `query_align`/`query_string` family is `query`,
  # `query_by_filename`, and `align`. `Report#align` and `#to_fasta` (the
  # sequences as BioRuby objects) are the alignment's rows and its `fasta`
  # writer.
  class MAFFT < Alignment::Factory
    RESERVED_OPTIONS = %w[--clustalout --phylipout --inputorder --help --version]

    def default_program : String
      "mafft"
    end

    def output_format : Output
      Output::Fasta
    end

    def writes_output_file? : Bool
      false
    end

    def reserved?(option : String) : Bool
      Alignment::Factory.named?(option, RESERVED_OPTIONS)
    end

    def arguments(input : String, output : String) : Array(String)
      @options + [input]
    end

    # A MAFFT report: an aligned multi-FASTA file. BioRuby's
    # `Bio::MAFFT::Report`.
    class Report < Alignment::MultiFastaFormat
    end
  end
end
