require "compress/gzip"
require "../errors"

module Bio::Structure
  # *bytes* unpacked if they start with the gzip magic number, else as given.
  # Raises `Bio::ParseError` for corrupt gzip data.
  def self.gunzip(bytes : Bytes) : Bytes
    return bytes unless bytes.size >= 2 && bytes[0] == 0x1f && bytes[1] == 0x8b
    Compress::Gzip::Reader.open(IO::Memory.new(bytes)) { |gz| gz.getb_to_end }
  rescue ex : Compress::Gzip::Error | Compress::Deflate::Error | IO::Error
    raise Bio::ParseError.new("Invalid gzip data: #{ex.message}", format: "gzip")
  end
end
