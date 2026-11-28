require "./remote"
require "./ccd"
require "./sifts"
require "./density"
require "./archive_metadata"
require "./pdb_mirror"
require "./mmcif"
require "./pdb_file"
require "file_utils"

module Bio::Structure
  # Atomic write: *bytes* to a temporary name beside *target*, then renamed,
  # so a failed or interrupted write leaves no partial file.
  # :nodoc:
  def self.write_atomically(target : String, bytes : Bytes) : Nil
    Dir.mkdir_p(File.dirname(target))
    tmp = "#{target}.#{Random::Secure.hex(4)}.part"
    begin
      File.write(tmp, bytes)
      File.rename(tmp, target)
    ensure
      File.delete(tmp) if File.exists?(tmp)
    end
  end

  module CCD
    # Chemical Component Dictionary entries fetched one at a time from RCSB
    # and kept in a local directory.
    #
    # ```
    # cache = Bio::Structure::CCD::Cache.new("ccd-cache")
    # atp = cache.get("ATP") # downloads once, then reads ccd-cache/ATP.cif
    # ```
    #
    # An ID is 1 to 7 letters or digits and is upper-cased (it cannot name
    # another path). A cached file is used as it is; there is no expiry, because
    # the dictionary changes slowly: `get(id, refresh: true)` downloads again.
    # A response that does not parse as a component with that ID is not
    # stored. With `offline: true` nothing is fetched and an ID that is not in
    # the cache raises `Bio::NetworkError`.
    class Cache
      URL = "https://files.rcsb.org/ligands/download"

      getter directory : String

      def initialize(@directory : String, @fetcher : Remote::Fetcher = Remote::HTTPFetcher.new, *, @url : String = URL, @offline : Bool = false)
      end

      def self.check_id(id : String) : String
        raise ArgumentError.new("Invalid component ID #{id.inspect}: expected 1 to 7 letters or digits") unless id.matches?(/\A[A-Za-z0-9]{1,7}\z/)
        id.upcase
      end

      def path(id : String) : String
        File.join(@directory, "#{Cache.check_id(id)}.cif")
      end

      def url(id : String) : String
        "#{@url}/#{Cache.check_id(id)}.cif"
      end

      def cached?(id : String) : Bool
        File.file?(path(id))
      end

      # The component *id*: from the cache, else downloaded and stored.
      def get(id : String, *, refresh : Bool = false) : Component
        code = Cache.check_id(id)
        target = path(code)
        if File.file?(target) && !refresh
          return read(File.read(target), code)
        end
        raise Bio::NetworkError.new("Component #{code} is not cached and the cache is offline", url: url(code)) if @offline
        bytes = Bio::Structure.gunzip(@fetcher.get(url(code)))
        component = read(String.new(bytes), code)
        Bio::Structure.write_atomically(target, bytes)
        component
      end

      # Components for each ID, in order, downloading those not cached.
      def get_all(ids : Enumerable(String), *, refresh : Bool = false) : Array(Component)
        ids.map { |i| get(i, refresh: refresh) }.to_a
      end

      private def read(text : String, code : String) : Component
        c = CCD.parse(text).first? || raise Bio::ParseError.new("No component in the file for #{code}", format: FORMAT)
        raise Bio::ParseError.new("The file for #{code} defines component #{c.id}", format: FORMAT) unless c.id.upcase == code
        c
      end
    end
  end

  # A client for the PDBe API and file server.
  #
  # ```
  # pdbe = Bio::Structure::PDBeClient.new
  # pdbe.summary("1ubq").title
  # pdbe.uniprot_mappings("1ubq").uniprot_position("A", 10)
  # pdbe.updated_structure("1cbs") # mmCIF with SIFTS annotation
  # pdbe.density_map("1ubq")       # the map PDBe calculates from the structure factors
  # ```
  #
  # Requests go through a `Remote::Fetcher`, so specs serve recorded bytes.
  # IDs are validated (`PDBe.check_id`) before they are put in a URL.
  class PDBeClient
    API_URL   = "https://www.ebi.ac.uk/pdbe/api"
    FILES_URL = "https://www.ebi.ac.uk/pdbe/entry-files"

    def initialize(@fetcher : Remote::Fetcher = Remote::HTTPFetcher.new, @api_url : String = API_URL, @files_url : String = FILES_URL)
    end

    def summary_url(id : String) : String
      "#{@api_url}/pdb/entry/summary/#{PDBe.check_id(id)}"
    end

    def mappings_url(id : String, database : String = "uniprot") : String
      raise ArgumentError.new("Invalid mapping database #{database.inspect}") unless database.matches?(/\A[a-z_]{2,20}\z/)
      "#{@api_url}/mappings/#{database}/#{PDBe.check_id(id)}"
    end

    def updated_cif_url(id : String) : String
      "#{@files_url}/download/#{PDBe.check_id(id)}_updated.cif"
    end

    def density_map_url(id : String) : String
      "#{@files_url}/#{PDBe.check_id(id)}.ccp4"
    end

    def summary(id : String) : PDBe::Summary
      PDBe.parse_summary(String.new(@fetcher.get(summary_url(id))))
    end

    # The SIFTS mapping of the entry to *database* (`"uniprot"` by default;
    # also `"pfam"`, `"cath"`, `"scop"`, `"interpro"`, ...).
    def mappings(id : String, database : String = "uniprot") : SIFTS::Mapping
      SIFTS.parse_mappings(String.new(@fetcher.get(mappings_url(id, database))))
    end

    def uniprot_mappings(id : String) : SIFTS::Mapping
      mappings(id, "uniprot")
    end

    # PDBe's updated mmCIF for the entry, read into a `Structure`.
    def updated_structure(id : String) : Structure
      MMCIFFile.read(String.new(Bio::Structure.gunzip(@fetcher.get(updated_cif_url(id)))))
    end

    def density_map(id : String) : Density::Map
      Density::Map.read(@fetcher.get(density_map_url(id)))
    end
  end

  # A client for EMDB.
  #
  # ```
  # emdb = Bio::Structure::EMDBClient.new
  # entry = emdb.entry("EMD-2500")
  # entry.resolution # Å
  # map = emdb.map("EMD-2500")
  # map.stats.mean # compare with entry.map.not_nil!.average
  # ```
  class EMDBClient
    API_URL = "https://www.ebi.ac.uk/emdb/api/entry"
    MAP_URL = "https://ftp.ebi.ac.uk/pub/databases/emdb/structures"

    def initialize(@fetcher : Remote::Fetcher = Remote::HTTPFetcher.new, @api_url : String = API_URL, @map_url : String = MAP_URL)
    end

    def entry_url(id : String) : String
      "#{@api_url}/#{EMDB.check_id(id)}"
    end

    # The primary map's URL: `.../EMD-2500/map/emd_2500.map.gz`.
    def map_url(id : String) : String
      code = EMDB.check_id(id)
      "#{@map_url}/#{code}/map/emd_#{code[4..]}.map.gz"
    end

    def entry(id : String) : EMDB::Entry
      EMDB.parse_entry(String.new(@fetcher.get(entry_url(id))))
    end

    def map(id : String) : Density::Map
      Density::Map.read(@fetcher.get(map_url(id)))
    end

    # Downloads the map to *directory* as `emd_<n>.map.gz` unless it is there,
    # and returns the path. The bytes are stored as served.
    def download_map(id : String, directory : String, *, overwrite : Bool = false) : String
      code = EMDB.check_id(id)
      target = File.join(directory, "emd_#{code[4..]}.map.gz")
      return target if File.file?(target) && !overwrite
      bytes = @fetcher.get(map_url(code))
      Density::Map.read(bytes) # refuse to store what is not a map
      Bio::Structure.write_atomically(target, bytes)
      target
    end
  end

  # A local copy of the wwPDB archive that downloads what it lacks.
  #
  # ```
  # mirror = Bio::Structure::PDBMirror.new("/data/pdb")
  # mirror.retrieve("1UBQ")                  # downloads unless present
  # s = mirror.read("1UBQ")                  # a Structure
  # report = mirror.sync(%w[1UBQ 1CRN 4HHB]) # only the missing ones
  # mirror.obsolete?("116L")                 # from the cached obsolete.dat
  # ```
  #
  # The layout is a `MirrorLayout`; files are stored gzip compressed as the
  # archive serves them, after a check that the bytes are valid gzip (a
  # truncated response is refused and nothing is written). Files are
  # written through a temporary name, so an interrupted run leaves no partial
  # file, and `retrieve` reuses a present file unless *overwrite*.
  class PDBMirror
    BASE_URL = "https://files.wwpdb.org/pub/pdb"

    record SyncReport, downloaded : Array(String), present : Array(String), failed : Hash(String, Exception)

    getter layout : MirrorLayout

    def initialize(root : String, layout : MirrorLayout::Layout = MirrorLayout::Layout::Divided,
                   @fetcher : Remote::Fetcher = Remote::HTTPFetcher.new, @base_url : String = BASE_URL)
      @layout = MirrorLayout.new(root, layout)
      @obsolete = nil.as(Array(Obsolete::Entry)?)
    end

    def url(id : String, format : MirrorLayout::Format = MirrorLayout::Format::MMCIF) : String
      "#{@base_url}/#{@layout.archive_path(id, format)}"
    end

    def path(id : String, format : MirrorLayout::Format = MirrorLayout::Format::MMCIF) : String
      @layout.path(id, format)
    end

    # The path of the file, downloaded if absent.
    def retrieve(id : String, format : MirrorLayout::Format = MirrorLayout::Format::MMCIF, *, overwrite : Bool = false) : String
      target = path(id, format)
      return target if File.file?(target) && !overwrite
      bytes = @fetcher.get(url(id, format))
      raise Bio::ParseError.new("The response for #{id} is not gzip data", format: "gzip") unless bytes.size >= 2 && bytes[0] == 0x1f && bytes[1] == 0x8b
      raise Bio::ParseError.new("Empty file for #{id}", format: format.to_s) if Bio::Structure.gunzip(bytes).empty?
      Bio::Structure.write_atomically(target, bytes)
      target
    end

    def read(id : String, format : MirrorLayout::Format = MirrorLayout::Format::MMCIF, *, overwrite : Bool = false) : Structure
      file = retrieve(id, format, overwrite: overwrite)
      text = String.new(Bio::Structure.gunzip(File.read(file).to_slice))
      case format
      in .pdb?   then PDBFile.read(text, id: MirrorLayout.check_id(id).upcase)
      in .mmcif? then MMCIFFile.read(text)
      in .pdbml? then PDBMLFile.read(text)
      end
    end

    # Downloads each of *ids* that is not present. A failure for one ID is
    # recorded in the report and does not stop the others.
    def sync(ids : Enumerable(String), format : MirrorLayout::Format = MirrorLayout::Format::MMCIF) : SyncReport
      downloaded = [] of String
      present = [] of String
      failed = {} of String => Exception
      ids.each do |id|
        begin
          if File.file?(path(id, format))
            present << id.upcase
          else
            retrieve(id, format)
            downloaded << id.upcase
          end
        rescue ex : Bio::Error | ArgumentError
          failed[id] = ex
        end
      end
      SyncReport.new(downloaded, present, failed)
    end

    # Downloads `obsolete.dat` into `data/status/` of the root (or reads the
    # copy there unless *refresh*) and returns its entries.
    def obsolete(*, refresh : Bool = false) : Array(Obsolete::Entry)
      cached = @obsolete
      return cached if cached && !refresh
      file = File.join(@layout.root, "data", "status", "obsolete.dat")
      if File.file?(file) && !refresh
        return @obsolete = Obsolete.parse(File.read(file))
      end
      bytes = @fetcher.get("#{@base_url}/data/status/obsolete.dat")
      entries = Obsolete.parse(String.new(bytes)) # parsed first, so a bad list is not stored
      Bio::Structure.write_atomically(file, bytes)
      @obsolete = entries
    end

    def obsolete?(id : String) : Bool
      code = MirrorLayout.check_id(id).upcase
      obsolete.any? { |e| e.id == code }
    end

    # The entries that replace *id* when it is obsolete, else `nil`.
    def replaced_by(id : String) : Array(String)?
      code = MirrorLayout.check_id(id).upcase
      obsolete.find { |e| e.id == code }.try(&.replaced_by)
    end

    # Local IDs of *format* that the cached obsolete list withdrew. Nothing is deleted.
    def obsolete_present(format : MirrorLayout::Format = MirrorLayout::Format::MMCIF) : Array(String)
      gone = obsolete.map(&.id).to_set
      @layout.ids(format).select { |i| gone.includes?(i) }
    end
  end
end
