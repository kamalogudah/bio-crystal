# Fuzzes one parser with mutated seed inputs. See fuzz/README.md.
#
#     crystal build --release fuzz/fuzz.cr -o bin/fuzz
#     bin/fuzz TARGET [ITERATIONS [SEED]]   # mutate the corpus
#     bin/fuzz TARGET --only ITERATION [SEED] # replay one mutated input
#     bin/fuzz TARGET --stress              # the generated stress inputs
#     bin/fuzz TARGET --replay FILE...      # replay saved inputs
#
# TARGET is one of fasta, fastq, genbank, embl, gff3, newick. Inputs are
# mutated from fuzz/corpus/TARGET and the regression cases in
# spec/fixtures/fuzz/TARGET. Before each input runs, it is written to
# fuzz/findings/current-TARGET, so a crash leaves it behind. Inputs that raise
# anything but a typed parse error, run longer than `time_limit`, or grow the
# heap by more than `heap_limit` (both scale with the input's size) are saved
# as fuzz/findings/TARGET-<sha256>.bin, and the process exits with status 1.
require "./harness"
require "./mutator"

module Fuzz
  ROOT        = Path[__DIR__].parent
  FINDINGS    = ROOT / "fuzz" / "findings"
  MAX_SIZE    = 64 * 1024
  STRESS_SIZE = 4 * 1024 * 1024
  # Nodes in the stress trees: a tree holds every node in memory, at a few
  # hundred bytes each, while the line-oriented formats hold one record.
  STRESS_NODES = 1_000_000

  # Each target runs an input through about ten parser modes, so the limits
  # allow a few seconds and a few hundred bytes of heap per input byte, far
  # above linear behaviour but far below a quadratic or unbounded one.
  def self.time_limit(input : Bytes) : Time::Span
    2.seconds + 3.seconds * (input.size / (1024 * 1024))
  end

  def self.heap_limit(input : Bytes) : Int64
    256_i64 * 1024 * 1024 + 1024_i64 * input.size
  end

  def self.corpus(target : String) : Array(Bytes)
    dirs = [ROOT / "fuzz" / "corpus" / target, ROOT / "spec" / "fixtures" / "fuzz" / target]
    files = dirs.flat_map { |dir| Dir.exists?(dir) ? Dir.children(dir).sort.map { |name| dir / name } : [] of Path }
    files.select! { |path| File.file?(path) && !path.basename.starts_with?('.') && path.basename != "README.md" }
    raise "no corpus for #{target}" if files.empty?
    files.map { |path| File.open(path, "rb", &.getb_to_end) }
  end

  # The seed of iteration *index* of a run with *seed*.
  def self.case_seed(seed : UInt64, index : Int64) : UInt64
    seed ^ (index.to_u64! &* 0x9E3779B97F4A7C15_u64) ^ 0xD1B54A32D192ED03_u64
  end

  def self.mutated(target : String, corpus : Array(Bytes), seed : UInt64, index : Int64) : Bytes
    rng = Random.new(case_seed(seed, index))
    mutate(rng, rng.pick(corpus), corpus, MAX_SIZE)
  end

  # Inputs no small mutation reaches: deep nesting, one very long line, and
  # declared sizes far beyond the data.
  def self.stress(target : String) : Array({String, Bytes})
    long = "A" * STRESS_SIZE
    cases = [
      {"long line without newline", long},
      {"many empty lines", "\n" * STRESS_SIZE},
      {"NUL bytes", "\0" * STRESS_SIZE},
    ]
    case target
    when "fasta"
      cases << {"long header", ">" + long}
      cases << {"many headers", ">\n" * (STRESS_SIZE // 2)}
    when "fastq"
      cases << {"long read", "@r\n#{long}\n+\n#{"I" * STRESS_SIZE}\n"}
      cases << {"unterminated quality", "@r\n#{long}\n+\nII\n"}
      cases << {"many titles", "@\n" * (STRESS_SIZE // 2)}
    when "genbank"
      cases << {"huge LOCUS length", "LOCUS       X 99999999999999 bp    DNA     linear   SYN 01-JAN-2026\nORIGIN\n        1 acgt\n//\n"}
      cases << {"deep location", "LOCUS       X 4 bp    DNA     linear   SYN 01-JAN-2026\nFEATURES             Location/Qualifiers\n     CDS             #{"join(" * 100_000}1..4#{")" * 100_000}\nORIGIN\n        1 acgt\n//\n"}
      cases << {"long qualifier", "LOCUS       X 4 bp    DNA     linear   SYN 01-JAN-2026\nFEATURES             Location/Qualifiers\n     CDS             1..4\n                     /note=\"#{long}\nORIGIN\n        1 acgt\n//\n"}
      cases << {"huge sequence position", "LOCUS       X 4 bp    DNA     linear   SYN 01-JAN-2026\nFEATURES             Location/Qualifiers\n     CDS             1..99999999999999999999\nORIGIN\n        1 acgt\n//\n"}
    when "embl"
      cases << {"huge ID length", "ID   X; SV 1; linear; DNA; STD; SYN; 99999999999999 BP.\nSQ   Sequence 99999999999999 BP;\n     acgt 4\n//\n"}
      cases << {"deep location", "ID   X; SV 1; linear; DNA; STD; SYN; 4 BP.\nFT   CDS             #{"complement(" * 100_000}1..4#{")" * 100_000}\nSQ   Sequence 4 BP;\n     acgt 4\n//\n"}
      cases << {"many XX lines", "ID   X; SV 1; linear; DNA; STD; SYN; 4 BP.\n" + "XX\n" * (STRESS_SIZE // 3)}
    when "gff3"
      cases << {"huge coordinates", "##gff-version 3\nc\t.\tgene\t1\t9223372036854775807\t.\t+\t.\tID=g\n"}
      cases << {"many parents", "##gff-version 3\n" + (0...50_000).join { |i| "c\t.\tgene\t1\t2\t.\t+\t.\tID=g#{i};Parent=g#{i + 1}\n" }}
      cases << {"parent cycle", "##gff-version 3\nc\t.\tgene\t1\t2\t.\t+\t.\tID=a;Parent=b\nc\t.\tgene\t1\t2\t.\t+\t.\tID=b;Parent=a\n"}
      cases << {"many attributes", "##gff-version 3\nc\t.\tgene\t1\t2\t.\t+\t.\t" + ("a=b;" * (STRESS_SIZE // 4)) + "\n"}
      cases << {"huge FASTA section", "##gff-version 3\n##FASTA\n>c\n" + long + "\n"}
    when "newick"
      cases << {"deep nesting", "(" * STRESS_NODES + "a" + ")" * STRESS_NODES + ";"}
      cases << {"unclosed nesting", "(" * STRESS_SIZE}
      cases << {"deep comments", "(a[" + "[" * STRESS_SIZE + "]);"}
      cases << {"wide polytomy", "(" + (["a"] * STRESS_NODES).join(',') + ");"}
      cases << {"long label", "(" + long + ");"}
      cases << {"long quoted label", "('" + long + ");"}
    end
    cases.map { |(name, text)| {name, text.to_slice} }
  end

  # Runs *input*; returns an error message for a finding, or `nil`.
  def self.run_one(target : String, input : Bytes) : {Outcome?, String?}
    File.write(FINDINGS / "current-#{target}", input)
    # The GC heap never shrinks, so its growth during this input is what the
    # input needed beyond earlier ones.
    heap_before = GC.stats.heap_size.to_i64
    started = Time.instant
    outcome = check(target, input)
    elapsed = Time.instant - started
    if elapsed > (limit = time_limit(input))
      return {outcome, "took #{elapsed.total_seconds.round(2)} s (limit #{limit.total_seconds.round(1)} s)"}
    end
    growth = GC.stats.heap_size.to_i64 - heap_before
    if growth > (limit = heap_limit(input))
      return {outcome, "heap grew by #{growth // (1024 * 1024)} MiB (limit #{limit // (1024 * 1024)} MiB)"}
    end
    {outcome, nil}
  rescue error : Finding
    {nil, "#{error.message}\n#{error.cause.try(&.backtrace?.try(&.first(8).join("\n")))}"}
  end

  def self.save(target : String, input : Bytes) : Path
    path = FINDINGS / "#{target}-#{Digest::SHA256.hexdigest(input)[0, 16]}.bin"
    File.write(path, input)
    path
  end

  def self.main(args : Array(String)) : Nil
    target = args[0]? || ""
    abort "usage: fuzz TARGET [ITERATIONS [SEED]] | --only N [SEED] | --stress | --replay FILE..." unless TARGETS.has_key?(target)
    Dir.mkdir_p(FINDINGS)
    # Lenient modes log every recovery; the fuzzer only needs the outcome.
    ::Log.setup(:none)
    counts = Hash(String, Int64).new(0_i64)
    findings = 0
    report = ->(label : String, input : Bytes) do
      findings += 1 if report_case(target, label, input, counts)
    end

    started = Time.instant
    dispatch(target, args, report)
    File.delete?(FINDINGS / "current-#{target}")
    elapsed = (Time.instant - started).total_seconds.round(1)
    summary = %w[parsed rejected unwritable finding].map { |key| "#{counts[key]} #{key}" }.join(", ")
    puts "#{target}: #{summary} in #{elapsed} s; heap #{GC.stats.heap_size // (1024 * 1024)} MiB"
    exit 1 if findings > 0
  end

  # Runs one input and records its outcome. Returns `true` if it was a finding.
  private def self.report_case(target : String, label : String, input : Bytes, counts : Hash(String, Int64)) : Bool
    outcome, problem = run_one(target, input)
    if problem
      path = save(target, input)
      STDERR.puts "FINDING #{label}: #{problem.size > 2000 ? problem[0, 2000] + "..." : problem}\n  saved #{path.relative_to(ROOT)} (#{input.size} bytes)"
      counts["finding"] += 1
      true
    else
      counts[outcome.to_s.downcase] += 1
      false
    end
  end

  # Runs the corpus, stress cases, one iteration, or replay files named by
  # *args*, reporting each input.
  private def self.dispatch(target : String, args : Array(String), report : Proc(String, Bytes, Nil)) : Nil
    case args[1]?
    when "--stress"
      stress(target).each { |(name, input)| report.call("stress #{name.inspect}", input) }
    when "--replay"
      args[2..].each { |file| report.call(file, File.open(file, "rb", &.getb_to_end)) }
    when "--only"
      index = args[2].to_i64
      seed = args[3]?.try(&.to_u64) || 1_u64
      input = mutated(target, corpus(target), seed, index)
      report.call("iteration #{index} seed #{seed}", input)
      STDOUT.write(input) if ENV["FUZZ_DUMP"]?
    else
      iterations = args[1]?.try(&.to_i64) || 10_000_i64
      seed = args[2]?.try(&.to_u64) || 1_u64
      inputs = corpus(target)
      inputs.each_with_index { |input, index| report.call("corpus #{index}", input) }
      iterations.times do |index|
        report.call("iteration #{index} seed #{seed} (bin/fuzz #{target} --only #{index} #{seed})",
          mutated(target, inputs, seed, index))
      end
    end
  end
end

Fuzz.main(ARGV)
