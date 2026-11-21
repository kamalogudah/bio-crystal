require "../remote_sequence"
require "../ncbi/rest"

module Bio
  class RemoteSequence
    # Fetches nucleotide FASTA regions with `Bio::NCBI::REST#efetch`
    # (`seq_start` and `seq_stop`, which are one-based and inclusive).
    class NCBIFetcher < Fetcher
      getter accession : String
      getter db : String

      # The identifier the service answered with first, to notice a revision.
      @served : String?
      @served_lock = Mutex.new

      def initialize(@client : NCBI::REST, @accession : String, @db : String = "nuccore")
        raise ArgumentError.new("accession must not be empty") if @accession.empty?
      end

      def origin : String
        "NCBI #{@db} #{@accession}"
      end

      def fetch(start : Int64, count : Int32) : Bytes
        params = NCBI::REST::Params{"seq_start" => (start + 1).to_s, "seq_stop" => (start + count).to_s}
        body = begin
          @client.efetch(@db, [@accession], rettype: "fasta", retmode: "text", params: params)
        rescue ex : Bio::NetworkError
          raise Residues::UnavailableSourceError.new("NCBI did not return the sequence (#{ex.message})", origin, ex)
        end
        header, newline, rest = body.partition('\n')
        unless header.starts_with?('>') && !newline.empty?
          raise Residues::UnavailableSourceError.new("NCBI returned something other than FASTA: #{body[0, 80].inspect}", origin)
        end
        check_served(header[1..].split(' ', 2).first)
        residues = rest.delete("\r\n ")
        if residues.bytesize != count
          raise Residues::StaleSourceError.new("NCBI returned #{residues.bytesize} residues for #{start}..#{start + count}, " \
                                               "expected #{count}: the record may have been revised or is shorter than its declared size", origin)
        end
        residues.to_slice.dup
      end

      # A versioned accession must be answered with that version. An
      # unversioned one may be answered with any, but with the same one every
      # time: a change means the record was revised under the sequence.
      private def check_served(served : String) : Nil
        if @accession.includes?('.')
          unless served.compare(@accession, case_insensitive: true) == 0
            raise Residues::StaleSourceError.new("NCBI answered with #{served} for #{@accession}", origin)
          end
        else
          previous = @served_lock.synchronize { @served ||= served }
          unless previous == served
            raise Residues::StaleSourceError.new("NCBI now answers #{@accession} with #{served}, earlier with #{previous}", origin)
          end
        end
      end
    end

    # The nucleotide record *accession* of the NCBI database *db*, of *size*
    # residues, through *client*. Use a versioned accession such as
    # `NC_000001.11` for residues that cannot change.
    def self.ncbi(client : NCBI::REST, accession : String, *, size : Int, db : String = "nuccore", rna : Bool = false,
                  block_size : Int32 = 131_072, cache_blocks : Int32 = 4) : RemoteSequence
      new(NCBIFetcher.new(client, accession, db), size: size.to_i64, rna: rna, block_size: block_size,
        cache_blocks: cache_blocks)
    end
  end
end
