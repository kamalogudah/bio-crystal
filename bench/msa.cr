# Pairwise alignment time and peak memory by method.
#
#   crystal build --release bench/msa.cr -o bin/bench_msa
#   bin/bench_msa full|linear|anchored LENGTH
#
# Aligns a deterministic pseudo-random DNA sequence of LENGTH bases with a copy
# that has 2% substitutions and short deletions and insertions. One mode per
# process, so peak resident memory is that mode's.
require "../src/bio-crystal"

mode = ARGV[0]? || abort("usage: bench_msa full|linear|anchored LENGTH")
length = (ARGV[1]? || "4000").to_i

rng = Random.new(20261121)
first = String.build { |io| length.times { io << "ACGT"[rng.rand(4)] } }
second = String.build do |io|
  first.each_char do |char|
    roll = rng.rand
    if roll < 0.01
      io << "ACGT"[rng.rand(4)]
    elsif roll < 0.015
      next
    elsif roll < 0.02
      io << char << "ACGT"[rng.rand(4)]
    else
      io << char
    end
  end
end

scoring = Bio::MSA::Scoring.nucleotide
aligner = Bio::MSA::Aligner.new(Bio::MSA::Profile.single(0, first), Bio::MSA::Profile.single(1, second), scoring)
started = Time.instant
ops, score = case mode
             when "full"     then aligner.full
             when "linear"   then aligner.linear
             when "anchored" then aligner.anchored(Bio::MSA::Anchors.find(first, second, 12), linear: true)
             else                 abort("unknown mode #{mode}")
             end
elapsed = Time.instant - started
rss = File.read("/proc/self/status").each_line.find(&.starts_with?("VmHWM:")).try(&.split[1].to_i) || 0
puts "mode=#{mode} length=#{length}x#{second.size} score=#{score} columns=#{ops.size} " \
     "time=#{elapsed.total_seconds.round(3)}s peak_rss=#{rss // 1024}MiB"
