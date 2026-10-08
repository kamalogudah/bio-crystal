require "file_utils"

# Directory of the shell scripts that `Bio::Command` specs run as programs.
COMMAND_SCRIPTS_ROOT = File.expand_path("command", __DIR__)

# Returns the absolute path of a test program in `spec/support/command`, e.g.
# `command_script("argv.sh")`.
#
# Raises if the script is missing or has lost its executable bit, so a broken
# checkout fails here rather than as a confusing `Bio::CommandError`.
def command_script(name : String) : String
  path = File.join(COMMAND_SCRIPTS_ROOT, name)
  raise ArgumentError.new("Missing test program: #{path}") unless File.file?(path)
  raise ArgumentError.new("Test program is not executable: #{path}") unless File::Info.executable?(path)
  path
end

# Creates an empty temporary directory, yields its path, and removes it afterwards.
def with_tempdir(& : String ->) : Nil
  path = File.tempname("bio-crystal-spec")
  Dir.mkdir(path)
  begin
    yield path
  ensure
    FileUtils.rm_rf(path)
  end
end
