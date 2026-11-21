require "./format"

module Bio::Motif
  # Motifs from AlignACE output: the sites listed under each `Motif N`
  # heading, counted into a PFM.
  #
  # ```
  # Motif 1
  # GTGACAC	1	+	24
  # GTGACAT	2	-	9
  # MAP Score: 8.9
  # ```
  #
  # A site line starts with the site's letters (A, C, G, T, and `N`, either
  # case), followed by whatever else AlignACE prints, which is kept. The
  # site letters are in the motif's orientation already (AlignACE prints
  # reverse-strand sites reverse complemented) and are counted as they are.
  # The sites block ends at the first line that is not a site line;
  # blank lines are skipped. `MAP Score:` after the sites is kept as
  # the `map_score` attribute and the raw site lines (as `sites`).
  # The PFM's name is `Motif N` and its id `N`.
  #
  # Lines outside a `Motif` block (the header with parameters and the input
  # sequences) are ignored. A site with an `N` or of a different length
  # from the first is a `Bio::ParseError` (format `AlignACE`), as is a
  # motif with no sites.
  #
  # **Not verified against AlignACE:** the program is not installed here and
  # no upstream output was imported. The reader follows the layout above,
  # which is what the format's documentation and other parsers describe,
  # and the specs use a hand-written file in that layout. Read-only; no writer.
  module AlignACE
    FORMAT = "AlignACE"

    # Reads every motif of *input* (text or an `IO`); an empty array if there is none.
    def self.read(input : String | IO) : Array(PFM)
      report = ReportText.read(input, FORMAT)
      motifs = [] of PFM
      number : String? = nil
      heading = -1
      sites = [] of String
      lines = [] of String
      score : String? = nil
      in_sites = false
      finish = -> {
        if (current = number)
          raise report.error("Motif #{current} has no sites", heading) if sites.empty?
          attributes = {"sites" => lines.dup} of String => Array(String)
          if (map_score = score)
            attributes["map_score"] = [map_score]
          end
          found = sites
          motifs << FormatSupport.build(report, heading, FORMAT) { PFM.from_sites(found, "ACGT", name: "Motif #{current}", id: current).with(attributes: attributes) }
        end
        sites = [] of String
        lines = [] of String
        score = nil
        in_sites = false
      }
      while line = report.gets
        text = line.strip
        if (match = text.match(/\AMotif\s+(\d+)\s*\z/))
          finish.call
          number = match[1]
          heading = report.index - 1
          in_sites = true
        elsif number && (match = text.match(/\AMAP Score:\s*(\S+)/))
          score = match[1]
          in_sites = false
        elsif in_sites && !text.empty?
          if (match = text.match(/\A([ACGTNacgtn]+)(?:\s|\z)/))
            letters = match[1].upcase
            raise report.error("Site #{letters} has an N", entry_id: number) if letters.includes?('N')
            raise report.error("Site #{letters} is #{letters.size} long, the first was #{sites.first.size}", entry_id: number) if !sites.empty? && letters.size != sites.first.size
            sites << letters
            lines << text
          else
            in_sites = false
          end
        end
      end
      finish.call
      motifs
    end

    # Reads the file at *path*.
    def self.open(path : Path | String) : Array(PFM)
      File.open(path, "rb") { |file| read(file) }
    end
  end
end
