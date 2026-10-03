# Turns the raw reports of bench/compare.sh into the Markdown tables of
# bench/README.md: absolute records/s, MiB/s, and peak RSS for every run, with
# bio-crystal's speedup over each baseline beside them.
#
#     crystal run bench/summarize.cr -- bench/results/RESULTS.txt
#
# Rows are grouped by the bio-crystal mode doing the same work. Biopython's
# GenBank `read` builds `SeqRecord`s with parsed locations, so it sits with
# `convert`; its `lowlevel` modes sit with `read`. The speedup is bio-crystal
# MiB/s over the baseline's MiB/s on the same input.

record Run, implementation : String, format : String, corpus : String, mode : String,
  records_per_second : Int64, mib_per_second : Float64, peak_rss : String

FORMATS = {"fa" => "FASTA", "fq" => "FASTQ", "gb" => "GenBank"}
ORDER   = ["bio-crystal", "BioRuby", "Biopython"]

# The bio-crystal mode that does the work of *run*.
def work(run : Run) : String
  return run.mode unless run.implementation == "Biopython"
  return "read" if run.mode == "lowlevel"
  run.format == "GenBank" && run.mode == "read" ? "convert" : run.mode
end

def parse(text : String) : Array(Run)
  text.split(/\n(?=\$ |implementation:)/).compact_map do |block|
    fields = block.lines.compact_map do |line|
      key, separator, value = line.partition(':')
      {key, value.strip} unless separator.empty?
    end.to_h
    next unless fields.has_key?("implementation")
    input = fields["input"].split.first
    corpus, _, extension = input.rpartition('.')
    throughput = fields["throughput"].match!(/(\d+) records\/s, ([\d.]+) MiB\/s/)
    Run.new(fields["implementation"].split.first, FORMATS.fetch(extension, extension), corpus,
      fields["mode"].split.first, throughput[1].to_i64, throughput[2].to_f, fields["peak RSS"])
  end
end

def table(io : IO, runs : Array(Run)) : Nil
  io.puts "| Corpus | Work | Implementation (mode) | Records/s | MiB/s | Peak RSS | bio-crystal speedup |"
  io.puts "| --- | --- | --- | ---: | ---: | ---: | ---: |"
  runs.group_by { |run| {run.corpus, work(run)} }.each do |(corpus, work), group|
    crystal = group.find { |run| run.implementation == "bio-crystal" }
    group.sort_by! { |run| {ORDER.index(run.implementation) || ORDER.size, run.mode} }
    group.each do |run|
      speedup = if run.implementation == "bio-crystal" || crystal.nil?
                  "—"
                else
                  "#{(crystal.mib_per_second / run.mib_per_second).round(1)}×"
                end
      io.puts "| #{corpus} | #{work} | #{run.implementation} (#{run.mode}) | " \
              "#{run.records_per_second.format} | #{run.mib_per_second} | #{run.peak_rss} | #{speedup} |"
    end
  end
end

abort "usage: summarize.cr RESULTS_FILE" unless ARGV.size == 1
runs = parse(File.read(ARGV[0]))
runs.group_by(&.format).each do |format, format_runs|
  puts "### #{format}"
  puts
  table(STDOUT, format_runs)
  puts
end
