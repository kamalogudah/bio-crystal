require "xml"
require "./mmcif"

module Bio::Structure
  # Reads PDBML/XML (wwPDB's XML rendering of mmCIF, `PDBx` namespace).
  #
  # ```
  # s = Bio::Structure::PDBMLFile.read(File.read("1crn.xml"))
  # ```
  #
  # Each `<PDBx:xxxCategory>` becomes the category `xxx`; every row element's
  # attributes and child elements become columns, so `<PDBx:atom_site id="1">
  # <PDBx:Cartn_x>17.047</PDBx:Cartn_x>…` reads like the mmCIF row. An element
  # with `xsi:nil="true"` is `?`. The resulting block goes through the same
  # mapping as mmCIF (see `MMCIFFile`). XML that is not well-formed, or has no
  # data block, raises `Bio::ParseError`. External entities are not loaded.
  module PDBMLFile
    def self.read(xml : String, *, chain : MMCIFFile::Chains = MMCIFFile::Chains::Auth) : Structure
      MMCIFFile.from_block(parse(xml), chain)
    end

    def self.read_file(path : Path | String, **options) : Structure
      read(File.read(path), **options)
    end

    def self.parse(xml : String) : CIF::DataBlock
      doc = begin
        XML.parse(xml, XML::ParserOptions::NONET | XML::ParserOptions::NOBLANKS)
      rescue ex : XML::Error
        raise Bio::ParseError.new("Malformed XML: #{ex.message}", format: "PDBML")
      end
      root = doc.root || raise Bio::ParseError.new("No root element", format: "PDBML")
      name = root["datablockName"]? || ""
      block = CIF::DataBlock.new(name)
      root.children.select(&.element?).each do |cat|
        cname = local(cat.name)
        next unless cname.ends_with?("Category")
        category = cname.chomp("Category").downcase
        columns = [] of String
        rows = [] of Hash(String, String)
        cat.children.select(&.element?).each do |row|
          h = {} of String => String
          row.attributes.each do |a|
            n = local(a.name).downcase
            next if n == "nil"
            h[n] = a.content
          end
          row.children.select(&.element?).each do |cell|
            n = local(cell.name).downcase
            nil_attr = cell.attributes.find { |a| local(a.name) == "nil" }
            h[n] = nil_attr && nil_attr.content == "true" ? "?" : cell.content.strip
          end
          h.each_key { |k| columns << k unless columns.includes?(k) }
          rows << h
        end
        next if columns.empty?
        data = [] of String
        rows.each { |h| columns.each { |c| data << (h[c]? || "?") } }
        block.add(CIF::Category.new(category, columns, data))
      end
      raise Bio::ParseError.new("No categories found", format: "PDBML") if block.categories.empty?
      block
    end

    private def self.local(name : String) : String
      i = name.rindex(':')
      i ? name[i + 1..] : name
    end
  end
end
