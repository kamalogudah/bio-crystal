require "http/client"
require "file_utils"
require "json"
require "./entities"
require "./pdb_file"
require "./mmcif"
require "./binary_cif"
require "./pdbml"
require "../errors"
require "./gzip"

module Bio::Structure
  # Fetching structures from RCSB and the AlphaFold database. This file is
  # not loaded by `require "bio-crystal"` (it pulls in `HTTP::Client`); use
  # `require "bio-crystal/bio/structure/remote"`. Nothing here
  # runs unless called; specs for it need no network (they use a `Fetcher`
  # that serves recorded bytes), and the live checks are tagged `network`.
  module Remote
    # Gets a URL's bytes. Replace it to serve recorded responses or to
    # change the transport.
    abstract class Fetcher
      abstract def get(url : String) : Bytes
    end

    # The default fetcher: HTTP GET over `HTTP::Client`, following up to 5
    # redirects, with a timeout. HTTP errors raise `Bio::NetworkError`.
    class HTTPFetcher < Fetcher
      def initialize(@timeout : Time::Span = 60.seconds)
      end

      def get(url : String) : Bytes
        target = url
        6.times do
          uri = URI.parse(target)
          begin
            HTTP::Client.new(uri) do |client|
              client.connect_timeout = @timeout
              client.read_timeout = @timeout
              response = client.get(uri.request_target, headers: HTTP::Headers{"User-Agent" => "bio-crystal"})
              if response.status.redirection? && (loc = response.headers["Location"]?)
                target = uri.resolve(loc).to_s
                next
              end
              unless response.success?
                raise Bio::NetworkError.new("Structure request failed", url: target, status_code: response.status_code,
                  server_message: response.body.strip.presence.try(&.[0, 200]))
              end
              return response.body.to_slice.dup
            end
          rescue ex : Bio::NetworkError
            raise ex
          rescue ex
            raise Bio::NetworkError.new("Structure transport failed", url: target, cause: ex)
          end
        end
        raise Bio::NetworkError.new("Too many redirects", url: url)
      end
    end
  end

  # Downloads entries from the wwPDB (via RCSB) into a local directory.
  #
  # ```
  # list = Bio::Structure::PDBList.new("pdb/")
  # path = list.retrieve("1CRN", Bio::Structure::PDBList::Format::MMCIF) # => "pdb/1crn.cif"
  # s = list.read("1CRN")
  # ```
  #
  # IDs are checked (`[0-9][A-Za-z0-9]{3}`, so no path or query can be
  # injected); gzip responses are unpacked; files are written through a
  # temporary name and renamed, so a failed download leaves no partial file;
  # an existing file is reused unless `overwrite`.
  class PDBList
    enum Format
      PDB
      MMCIF
      BCIF
      PDBML

      def extension : String
        case self
        in .pdb?   then "pdb"
        in .mmcif? then "cif"
        in .bcif?  then "bcif"
        in .pdbml? then "xml"
        end
      end
    end

    FILES_URL  = "https://files.rcsb.org/download"
    MODELS_URL = "https://models.rcsb.org"

    getter directory : String

    def initialize(@directory : String, @fetcher : Remote::Fetcher = Remote::HTTPFetcher.new,
                   @files_url : String = FILES_URL, @models_url : String = MODELS_URL)
    end

    def self.check_id(id : String) : String
      raise ArgumentError.new("Invalid PDB ID #{id.inspect}: expected a digit and three letters or digits") unless id.matches?(/\A[0-9][A-Za-z0-9]{3}\z/)
      id.upcase
    end

    def url(id : String, format : Format = Format::MMCIF) : String
      code = PDBList.check_id(id)
      case format
      in .bcif?  then "#{@models_url}/#{code}.bcif"
      in .pdbml? then "#{@files_url}/#{code}.xml"
      in .pdb?   then "#{@files_url}/#{code}.pdb"
      in .mmcif? then "#{@files_url}/#{code}.cif"
      end
    end

    def path(id : String, format : Format = Format::MMCIF) : String
      File.join(@directory, "#{PDBList.check_id(id).downcase}.#{format.extension}")
    end

    def retrieve(id : String, format : Format = Format::MMCIF, *, overwrite : Bool = false) : String
      target = path(id, format)
      return target if File.file?(target) && !overwrite
      bytes = Bio::Structure.gunzip(@fetcher.get(url(id, format)))
      raise Bio::ParseError.new("Empty response for #{id}", format: format.to_s) if bytes.empty?
      Dir.mkdir_p(@directory)
      tmp = "#{target}.#{Random::Secure.hex(4)}.part"
      begin
        File.write(tmp, bytes)
        File.rename(tmp, target)
      ensure
        File.delete(tmp) if File.exists?(tmp)
      end
      target
    end

    def read(id : String, format : Format = Format::MMCIF, *, overwrite : Bool = false) : Structure
      file = retrieve(id, format, overwrite: overwrite)
      case format
      in .pdb?   then PDBFile.read_file(file, id: PDBList.check_id(id))
      in .mmcif? then MMCIFFile.read_file(file)
      in .bcif?  then BinaryCIFFile.read_file(file)
      in .pdbml? then PDBMLFile.read_file(file)
      end
    end
  end

  # Predicted structures from the AlphaFold Protein Structure Database.
  #
  # ```
  # af = Bio::Structure::AlphaFold.new
  # af.predictions("P69905").first.cif_url
  # s = af.fetch("P69905") # the CIF model as a Structure
  # ```
  #
  # In AlphaFold models the B-factor column holds pLDDT (0–100), so
  # `Atom#bfactor` is the per-residue confidence. The UniProt accession is
  # validated against the UniProt format before it is put in a URL.
  class AlphaFold
    API_URL = "https://alphafold.ebi.ac.uk/api/prediction"

    record Prediction, entry_id : String, accession : String, pdb_url : String?, cif_url : String?, bcif_url : String?,
      version : Int32?, sequence_length : Int32?

    UNIPROT_RE = /\A(?:[OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9](?:[A-Z][A-Z0-9]{2}[0-9]){1,2})\z/

    def initialize(@fetcher : Remote::Fetcher = Remote::HTTPFetcher.new, @api_url : String = API_URL)
    end

    def self.check_accession(accession : String) : String
      acc = accession.upcase
      raise ArgumentError.new("Invalid UniProt accession #{accession.inspect}") unless acc.matches?(UNIPROT_RE)
      acc
    end

    def predictions(accession : String) : Array(Prediction)
      body = String.new(@fetcher.get("#{@api_url}/#{AlphaFold.check_accession(accession)}"))
      AlphaFold.parse_predictions(body)
    end

    def self.parse_predictions(json : String) : Array(Prediction)
      data = begin
        JSON.parse(json)
      rescue ex : JSON::ParseException
        raise Bio::ParseError.new("Invalid AlphaFold JSON: #{ex.message}", format: "AlphaFold")
      end
      array = data.as_a? || raise Bio::ParseError.new("AlphaFold response is not a list", format: "AlphaFold")
      array.map do |e|
        h = e.as_h? || raise Bio::ParseError.new("AlphaFold entry is not an object", format: "AlphaFold")
        entry = h["entryId"]?.try(&.as_s?) || raise Bio::ParseError.new("AlphaFold entry has no entryId", format: "AlphaFold")
        Prediction.new(entry, h["uniprotAccession"]?.try(&.as_s?) || "", h["pdbUrl"]?.try(&.as_s?), h["cifUrl"]?.try(&.as_s?),
          h["bcifUrl"]?.try(&.as_s?), h["latestVersion"]?.try(&.as_i?), h["sequenceLength"]?.try(&.as_i?))
      end
    end

    # The first prediction for *accession*, as a `Structure` read from the
    # format named (`:cif`, `:pdb`, or `:bcif`). Raises `KeyError` if the
    # entry lacks that format or has no prediction.
    def fetch(accession : String, format : Symbol = :cif) : Structure
      pred = predictions(accession).first? || raise KeyError.new("No AlphaFold prediction for #{accession}")
      case format
      when :cif
        url = pred.cif_url || raise KeyError.new("No CIF model for #{accession}")
        MMCIFFile.read(String.new(Bio::Structure.gunzip(@fetcher.get(url))))
      when :pdb
        url = pred.pdb_url || raise KeyError.new("No PDB model for #{accession}")
        PDBFile.read(String.new(Bio::Structure.gunzip(@fetcher.get(url))), id: pred.entry_id)
      when :bcif
        url = pred.bcif_url || raise KeyError.new("No BinaryCIF model for #{accession}")
        BinaryCIFFile.read(Bio::Structure.gunzip(@fetcher.get(url)))
      else
        raise ArgumentError.new("Unknown format #{format.inspect} (use :cif, :pdb, or :bcif)")
      end
    end
  end
end

require "./remote_services"
