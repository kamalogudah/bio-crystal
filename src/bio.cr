require "./bio/errors"
require "./bio/coordinates"
require "./bio/location"
require "./bio/data/na"
require "./bio/data/aa"
require "./bio/data/codon_table"
require "./bio/sequence"
require "./bio/db"
require "./bio/format_detector"
require "./bio/io/flat_file"
require "./bio/db/tagged"
require "./bio/db/fasta"
require "./bio/db/fastq"
require "./bio/db/genbank"
require "./bio/db/embl"
require "./bio/db/uniprotkb"
require "./bio/db/gff3"
require "./bio/tree"
require "./bio/db/newick"

# Public namespace for bio-crystal.
module Bio
  VERSION = "0.1.0"
end
