module Bio
  # :nodoc:
  #
  # Returns *items* as a read-only `Slice` that no one else can change: a
  # read-only slice is returned as is, and anything else is copied first.
  # Records store their lists this way so a getter can hand out the list
  # without copying and without letting callers change the record (writing to
  # a read-only slice raises).
  def self.read_only(items : Enumerable(T)) : Slice(T) forall T
    return items if items.is_a?(Slice(T)) && items.read_only?
    # `Array#to_a` returns the receiver, which its owner could still change.
    array = items.is_a?(Array) ? items.dup : items.to_a
    Slice.new(array.to_unsafe, array.size, read_only: true)
  end
end
