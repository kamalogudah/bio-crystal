require "./structure/linalg"
require "./structure/entities"
require "./structure/symmetry"
require "./structure/domains"
require "./structure/quaternary_symmetry"
require "./structure/assembly"
require "./structure/crystal"
require "./structure/pdb_file"
require "./structure/mmcif"
require "./structure/binary_cif"
require "./structure/pdbml"
require "./structure/superposition"
require "./structure/neighbor"
require "./structure/analysis"
require "./structure/polypeptide"
require "./structure/alignment"
require "./structure/ce_align"
require "./structure/fatcat"
require "./structure/multiple_alignment"
require "./structure/qs_align"
require "./structure/tools"
require "./structure/dssp"
require "./structure/density"
require "./structure/ccd"
require "./structure/contacts"
require "./structure/chemistry"
require "./structure/seqres"
require "./structure/sifts"
require "./structure/base_pair"
require "./structure/archive_metadata"
require "./structure/pdb_mirror"
require "./structure/gzip"

module Bio::Structure
  # Reads a structure from *path*, choosing the format from the extension
  # (`.pdb`, `.ent`, `.cif`/`.mmcif`, `.bcif`, `.xml`/`.pdbml`) or, for
  # other extensions, from the content (a first line other than comments
  # starting `data_` is mmCIF, `<` is PDBML, anything else PDB). A `.gz` file is unpacked first.
  def self.read(path : Path | String) : Structure
    bytes = gunzip(File.read(path).to_slice)
    name = File.basename(path.to_s).chomp(".gz")
    ext = File.extname(name).downcase
    base = name.chomp(File.extname(name))
    case ext
    when ".bcif"
      BinaryCIFFile.read(bytes)
    when ".cif", ".mmcif"
      MMCIFFile.read(String.new(bytes))
    when ".xml", ".pdbml"
      PDBMLFile.read(String.new(bytes))
    when ".pdb", ".ent"
      PDBFile.read(String.new(bytes), id: base.sub(/\Apdb/, ""))
    else
      text = String.new(bytes)
      head = text.each_line.map(&.lstrip).find { |l| !l.empty? && !l.starts_with?('#') } || ""
      if head.downcase.starts_with?("data_")
        MMCIFFile.read(text)
      elsif head.starts_with?('<')
        PDBMLFile.read(text)
      else
        PDBFile.read(text, id: base)
      end
    end
  end
end
