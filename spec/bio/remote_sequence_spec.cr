require "../spec_helper"
require "../../src/bio/remote_sequence/ncbi"

# A fetcher over an in-memory record that counts requests and can be told to
# fail or to answer wrongly.
private class FakeFetcher < Bio::RemoteSequence::Fetcher
  getter requests = [] of {Int64, Int32}
  property failure : Exception?
  property drop : Int32 = 0

  def initialize(@residues : String)
  end

  def origin : String
    "fake://record"
  end

  def fetch(start : Int64, count : Int32) : Bytes
    @requests << {start, count}
    if failure = @failure
      raise failure
    end
    @residues.byte_slice(start, count - @drop).to_slice.dup
  end
end

# An NCBI transport that serves FASTA regions of *records* (accession =>
# {served id, residues}) for efetch seq_start/seq_stop, as EFetch does.
private class FastaTransport < Bio::NCBI::Transport
  getter forms = [] of URI::Params
  property status = 200
  property record : Hash(String, {String, String})

  def initialize(@record)
  end

  def post(url : String, form : String) : HTTP::Client::Response
    params = URI::Params.parse(form)
    @forms << params
    return HTTP::Client::Response.new(HTTP::Status.new(@status), "<ERROR>boom</ERROR>") unless @status == 200
    served, residues = @record[params["id"]]
    from = params["seq_start"].to_i - 1
    to = params["seq_stop"].to_i
    slice = residues.byte_slice(from, to - from)
    body = String.build do |io|
      io << '>' << served << " Test sequence\n"
      slice.each_char.each_slice(70) { |line| io << line.join << '\n' }
    end
    HTTP::Client::Response.new(HTTP::Status::OK, body)
  end
end

private def ncbi_client(transport : Bio::NCBI::Transport) : Bio::NCBI::REST
  Bio::NCBI::REST.new(email: "dev@example.org", api_key: nil, transport: transport, clock: FakeClock.new,
    rate_limiter: Bio::NCBI::RateLimiter.new(1000.0, FakeClock.new), max_retries: 0)
end

private TEXT = (0...1000).map { |i| "ACGTNacgtn"[(i * 3 + i // 7) % 10] }.join

describe Bio::RemoteSequence do
  it "fetches nothing when made, and one block for reads inside it" do
    fetcher = FakeFetcher.new(TEXT)
    sequence = Bio::RemoteSequence.new(fetcher, size: 1000_i64, block_size: 100)
    fetcher.requests.should be_empty
    view = sequence[250, 30].reverse_complement
    sequence.size.should eq(1000)
    fetcher.requests.should be_empty
    view.to_s.should eq(Bio::Residues::Text.new(TEXT)[250, 30].reverse_complement.to_s)
    fetcher.requests.should eq([{200_i64, 100}])
    sequence[210, 50].to_s.should eq(TEXT.byte_slice(210, 50))
    sequence.byte_at(299).should eq(TEXT.to_unsafe[299])
    fetcher.requests.size.should eq(1)
  end

  it "agrees with String on every slice and residue, with a short last block" do
    fetcher = FakeFetcher.new(TEXT.byte_slice(0, 457))
    sequence = Bio::RemoteSequence.new(fetcher, size: 457_i64, block_size: 64, cache_blocks: 2)
    text = TEXT.byte_slice(0, 457)
    (-460..460).step(11) do |start|
      {0, 1, 63, 64, 65, 200, 457}.each do |count|
        expected = begin
          text.byte_slice(start, count)
        rescue IndexError
          nil
        end
        actual = begin
          sequence[start, count].to_s
        rescue IndexError
          nil
        end
        actual.should eq(expected), "start=#{start} count=#{count}"
      end
    end
    (0...457).each { |i| sequence.byte_at(i).should eq(text.to_unsafe[i]) }
    sequence.to_s.should eq(text)
  end

  it "keeps the most recently used blocks only" do
    fetcher = FakeFetcher.new(TEXT)
    sequence = Bio::RemoteSequence.new(fetcher, size: 1000_i64, block_size: 100, cache_blocks: 2)
    sequence.byte_at(0)   # block 0
    sequence.byte_at(150) # block 1
    sequence.byte_at(5)   # block 0 again: cached, and now most recent
    sequence.byte_at(250) # block 2 evicts block 1
    sequence.byte_at(5)   # still cached
    fetcher.requests.size.should eq(3)
    sequence.byte_at(150) # was evicted
    fetcher.requests.size.should eq(4)
    sequence.fetches.should eq(4)
  end

  it "reports an unreachable service as unavailable, keeps the cause, and retries later" do
    fetcher = FakeFetcher.new(TEXT)
    sequence = Bio::RemoteSequence.new(fetcher, size: 1000_i64, block_size: 100)
    fetcher.failure = Bio::Residues::UnavailableSourceError.new("down", "fake://record")
    expect_raises(Bio::Residues::UnavailableSourceError, /down.*fake:\/\/record/) { sequence[0, 10].to_s }
    fetcher.failure = nil
    sequence[0, 10].to_s.should eq(TEXT.byte_slice(0, 10)) # a failure is not cached
  end

  it "reports a response of the wrong length as stale" do
    fetcher = FakeFetcher.new(TEXT)
    fetcher.drop = 3
    sequence = Bio::RemoteSequence.new(fetcher, size: 1000_i64, block_size: 100)
    error = expect_raises(Bio::Residues::StaleSourceError, /expected 100/) { sequence[0, 10].to_s }
    error.origin.should eq("fake://record")
  end

  it "validates its arguments" do
    fetcher = FakeFetcher.new("")
    expect_raises(ArgumentError) { Bio::RemoteSequence.new(fetcher, size: -1_i64) }
    expect_raises(ArgumentError) { Bio::RemoteSequence.new(fetcher, size: 1_i64, block_size: 0) }
    expect_raises(ArgumentError) { Bio::RemoteSequence.new(fetcher, size: 1_i64, cache_blocks: 0) }
  end

  it "is safe to read from several fibers" do
    fetcher = FakeFetcher.new(TEXT)
    sequence = Bio::RemoteSequence.new(fetcher, size: 1000_i64, block_size: 100, cache_blocks: 3)
    done = Channel(Bool).new
    8.times do |worker|
      spawn do
        50.times { |i| sequence[(i * 37 + worker * 11) % 900, 60].to_s.should eq(TEXT.byte_slice((i * 37 + worker * 11) % 900, 60)) }
        done.send(true)
      end
    end
    8.times { done.receive }
  end

  describe ".ncbi (on the existing NCBI client)" do
    it "fetches the requested region with seq_start and seq_stop, one-based and inclusive" do
      transport = FastaTransport.new({"NC_000001.11" => {"NC_000001.11", TEXT}})
      sequence = Bio::RemoteSequence.ncbi(ncbi_client(transport), "NC_000001.11", size: 1000, block_size: 200)
      transport.forms.should be_empty
      sequence[205, 20].to_s.should eq(TEXT.byte_slice(205, 20))
      transport.forms.size.should eq(1)
      form = transport.forms.first
      form["db"].should eq("nuccore")
      form["id"].should eq("NC_000001.11")
      form["rettype"].should eq("fasta")
      form["seq_start"].should eq("201")
      form["seq_stop"].should eq("400")
      sequence[300, 5].to_s.should eq(TEXT.byte_slice(300, 5))
      transport.forms.size.should eq(1)
      sequence[990, 10].to_s.should eq(TEXT.byte_slice(990, 10))
      transport.forms.last["seq_stop"].should eq("1000")
    end

    it "reports a server error as unavailable, with the NetworkError as its cause" do
      transport = FastaTransport.new({"X" => {"X", TEXT}})
      transport.status = 500
      sequence = Bio::RemoteSequence.ncbi(ncbi_client(transport), "X", size: 1000)
      error = expect_raises(Bio::Residues::UnavailableSourceError, /did not return the sequence/) { sequence[0, 5].to_s }
      error.cause.should be_a(Bio::NetworkError)
      error.origin.should eq("NCBI nuccore X")
    end

    it "reports an accession version that is not the one asked for as stale" do
      transport = FastaTransport.new({"NC_000001.11" => {"NC_000001.12", TEXT}})
      sequence = Bio::RemoteSequence.ncbi(ncbi_client(transport), "NC_000001.11", size: 1000)
      expect_raises(Bio::Residues::StaleSourceError, /answered with NC_000001.12 for NC_000001.11/) { sequence[0, 5].to_s }
    end

    it "reports a record revised between requests when the accession has no version" do
      records = {"NC_000001" => {"NC_000001.11", TEXT}}
      transport = FastaTransport.new(records)
      sequence = Bio::RemoteSequence.ncbi(ncbi_client(transport), "NC_000001", size: 1000, block_size: 100)
      sequence[0, 5].to_s.should eq(TEXT.byte_slice(0, 5))
      transport.record = {"NC_000001" => {"NC_000001.12", TEXT}}
      expect_raises(Bio::Residues::StaleSourceError, /now answers NC_000001 with NC_000001.12, earlier with NC_000001.11/) do
        sequence[500, 5].to_s
      end
    end

    it "reports a record shorter than its declared size as stale" do
      transport = FastaTransport.new({"S.1" => {"S.1", TEXT.byte_slice(0, 600)}})
      sequence = Bio::RemoteSequence.ncbi(ncbi_client(transport), "S.1", size: 1000, block_size: 500)
      sequence[0, 10].to_s.should eq(TEXT.byte_slice(0, 10))
      expect_raises(Bio::Residues::StaleSourceError, /expected 500/) { sequence[600, 10].to_s }
    end

    network_it "reads a region of a real record from NCBI" do
      sequence = Bio::RemoteSequence.ncbi(live_client, "NC_001422.1", size: 5386)
      sequence[0, 10].to_s.should eq("GAGTTTTATC")
    end
  end
end
