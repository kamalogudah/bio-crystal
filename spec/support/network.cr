# Tag for examples that need network access. The default offline run excludes
# them with `crystal spec --tag '~network'`.
NETWORK_TAG = "network"

# Returns `true` when network specs are allowed to reach remote services.
# Set `BIO_NETWORK=1` to enable them.
def network_enabled? : Bool
  ENV["BIO_NETWORK"]? == "1"
end

# Defines an example tagged `network`. Unless `network_enabled?`, the example is
# reported as pending without running its body, so a plain `crystal spec` stays
# offline even when the tag filter is omitted.
def network_it(description : String, file = __FILE__, line = __LINE__, end_line = __END_LINE__, &block : ->)
  it(description, file, line, end_line, tags: NETWORK_TAG) do
    pending!("network access disabled; set BIO_NETWORK=1 to run") unless network_enabled?
    block.call
  end
end
