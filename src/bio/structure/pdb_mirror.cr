require "./gzip"
require "../errors"

module Bio::Structure
  # The layout of a local copy of the wwPDB archive, and the files that
  # describe it. Nothing here touches the network; downloading is
  # `PDBMirror` in `bio-crystal/bio/structure/remote`.
  #
  # ```
  # layout = Bio::Structure::MirrorLayout.new("/data/pdb")
  # layout.path("1UBQ", Bio::Structure::MirrorLayout::Format::MMCIF)
  # # => "/data/pdb/data/structures/divided/mmCIF/ub/1ubq.cif.gz"
  # layout.ids(Bio::Structure::MirrorLayout::Format::MMCIF) # entries present
  # ```
  #
  # ## Layouts
  #
  # `Divided` follows the archive's own tree: the files are grouped in
  # directories named by the two middle characters of the ID,
  # `data/structures/divided/mmCIF/ub/1ubq.cif.gz` and
  # `data/structures/divided/pdb/ub/pdb1ubq.ent.gz`
  # (PDBML: `.../divided/XML/ub/1ubq.xml.gz`). `All` is the archive's
  # one-directory copy: `data/structures/all/mmCIF/1ubq.cif.gz`,
  # `data/structures/all/pdb/pdb1ubq.ent.gz`. `Flat` puts the files directly under
  # the root: `1ubq.cif.gz`, `pdb1ubq.ent.gz`. All files are kept gzip
  # compressed, as the archive serves them; `Bio::Structure.read` and
  # `PDBMirror#read` decompress.
  #
  # IDs are four characters, a digit then three letters or digits, and are
  # lower-cased in paths; anything else raises `ArgumentError`, so an ID can
  # never name a file outside the root.
  class MirrorLayout
    enum Layout
      Divided
      All
      Flat
    end

    enum Format
      PDB
      MMCIF
      PDBML

      def directory : String
        case self
        in .pdb?   then "pdb"
        in .mmcif? then "mmCIF"
        in .pdbml? then "XML"
        end
      end

      def file_name(code : String) : String
        case self
        in .pdb?   then "pdb#{code}.ent.gz"
        in .mmcif? then "#{code}.cif.gz"
        in .pdbml? then "#{code}.xml.gz"
        end
      end

      # The ID of a file name of this format, or `nil`.
      def id_of(file : String) : String?
        re = case self
             in .pdb?   then /\Apdb([0-9][a-z0-9]{3})\.ent\.gz\z/
             in .mmcif? then /\A([0-9][a-z0-9]{3})\.cif\.gz\z/
             in .pdbml? then /\A([0-9][a-z0-9]{3})\.xml\.gz\z/
             end
        file.match(re).try(&.[1])
      end
    end

    getter root : String
    getter layout : Layout

    def initialize(@root : String, @layout : Layout = Layout::Divided)
    end

    # The ID in lower case. Raises `ArgumentError` when it is not a PDB ID.
    def self.check_id(id : String) : String
      raise ArgumentError.new("Invalid PDB ID #{id.inspect}: expected a digit and three letters or digits") unless id.matches?(/\A[0-9][A-Za-z0-9]{3}\z/)
      id.downcase
    end

    # The directory holding *format* files.
    def directory(format : Format, id : String? = nil) : String
      case @layout
      in .divided?
        base = File.join(@root, "data", "structures", "divided", format.directory)
        id ? File.join(base, MirrorLayout.check_id(id)[1, 2]) : base
      in .all?
        File.join(@root, "data", "structures", "all", format.directory)
      in .flat?
        @root
      end
    end

    # The path of the file for *id*.
    def path(id : String, format : Format = Format::MMCIF) : String
      code = MirrorLayout.check_id(id)
      File.join(directory(format, code), format.file_name(code))
    end

    # The path of the file under the archive root, with `/` separators: the
    # path a download of it would use below `pub/pdb/` on the server. `Flat`
    # has the same shape as `All`, because the server has no flat layout.
    def archive_path(id : String, format : Format = Format::MMCIF) : String
      code = MirrorLayout.check_id(id)
      if @layout.divided?
        "data/structures/divided/#{format.directory}/#{code[1, 2]}/#{format.file_name(code)}"
      else
        "data/structures/all/#{format.directory}/#{format.file_name(code)}"
      end
    end

    def exists?(id : String, format : Format = Format::MMCIF) : Bool
      File.file?(path(id, format))
    end

    # The IDs of the *format* files present, sorted, upper case. A directory
    # that does not exist gives none. Files with other names are ignored.
    def ids(format : Format = Format::MMCIF) : Array(String)
      found = [] of String
      case @layout
      in .divided?
        base = directory(format)
        return found unless Dir.exists?(base)
        Dir.each_child(base) do |sub|
          dir = File.join(base, sub)
          next unless File.directory?(dir) && sub.matches?(/\A[a-z0-9]{2}\z/)
          Dir.each_child(dir) do |f|
            if (code = format.id_of(f)) && code[1, 2] == sub
              found << code.upcase
            end
          end
        end
      in .all?, .flat?
        base = directory(format)
        return found unless Dir.exists?(base)
        Dir.each_child(base) do |f|
          if (code = format.id_of(f)) && File.file?(File.join(base, f))
            found << code.upcase
          end
        end
      end
      found.sort!
    end

    # IDs whose file is present but is not valid non-empty gzip data (a partial
    # transfer, plain text error page, or empty file). Reads each file completely.
    def corrupt(format : Format = Format::MMCIF) : Array(String)
      ids(format).select do |id|
        bytes = File.read(path(id, format)).to_slice
        next true unless bytes.size >= 2 && bytes[0] == 0x1f && bytes[1] == 0x8b
        begin
          Bio::Structure.gunzip(bytes).empty?
        rescue Bio::ParseError
          true
        end
      end
    end
  end

  # The wwPDB list of withdrawn entries (`obsolete.dat`) and the entries that
  # replace them.
  module Obsolete
    record Entry, id : String, date : Time, replaced_by : Array(String)

    MONTHS = %w[JAN FEB MAR APR MAY JUN JUL AUG SEP OCT NOV DEC]

    # Reads the file: `OBSLTE    31-JUL-94 116L     216L`, the withdrawal date
    # (two-digit year: 71 to 99 are 1971-1999, 00 to 70 are 2000-2070), the
    # obsolete ID, and zero or more IDs of the entries that replace it. Lines
    # that do not start `OBSLTE` and blank lines are skipped (the title line);
    # a line that does but is malformed raises `Bio::ParseError` with its number.
    def self.parse(text : String) : Array(Entry)
      list = [] of Entry
      text.each_line.with_index(1) do |raw, ln|
        line = raw.rstrip
        next unless line.starts_with?("OBSLTE")
        f = line.split
        if f.size < 3
          raise Bio::ParseError.new("Obsolete record has no date and ID", format: "obsolete.dat", line_number: ln.to_i64)
        end
        m = f[1].match(/\A(\d{1,2})-([A-Z]{3})-(\d{2})\z/) || raise Bio::ParseError.new("Bad date #{f[1].inspect}", format: "obsolete.dat", line_number: ln.to_i64)
        month = MONTHS.index(m[2]) || raise Bio::ParseError.new("Bad month #{m[2].inspect}", format: "obsolete.dat", line_number: ln.to_i64)
        yy = m[3].to_i
        year = yy >= 71 ? 1900 + yy : 2000 + yy
        date = begin
          Time.utc(year, month + 1, m[1].to_i)
        rescue ArgumentError
          raise Bio::ParseError.new("Bad date #{f[1].inspect}", format: "obsolete.dat", line_number: ln.to_i64)
        end
        ids = f[2..].map(&.upcase)
        unless ids.all?(&.matches?(/\A[0-9][A-Z0-9]{3}\z/))
          raise Bio::ParseError.new("Bad PDB ID in #{ids.inspect}", format: "obsolete.dat", line_number: ln.to_i64)
        end
        list << Entry.new(ids[0], date, ids[1..])
      end
      list
    end
  end
end
