# Absolute path of the directory holding spec fixtures.
FIXTURES_ROOT = File.expand_path("../fixtures", __DIR__)

# Returns the absolute path of a fixture, e.g. `fixture_path("fasta", "example1.txt")`.
#
# Raises if the path escapes `spec/fixtures` or the file does not exist, so a
# typo fails loudly instead of yielding an empty input.
def fixture_path(*parts : String) : String
  path = File.expand_path(File.join(*parts), FIXTURES_ROOT)
  unless path.starts_with?(FIXTURES_ROOT + File::SEPARATOR)
    raise ArgumentError.new("Fixture path escapes #{FIXTURES_ROOT}: #{File.join(*parts)}")
  end
  unless File.file?(path)
    raise ArgumentError.new("Missing fixture: #{path}")
  end
  path
end

# Opens a fixture for binary reading, yields the `File`, and closes it afterwards.
def fixture_io(*parts : String, & : File -> T) : T forall T
  File.open(fixture_path(*parts), "rb") { |file| yield file }
end
