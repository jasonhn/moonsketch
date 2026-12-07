///|
/// Collapsing dense bucket store for non-negative logarithmic indices.
#derive(Eq, Debug)
priv struct DenseStore {
  mut offset : Int32
  mut counts : Array[Int64]
  mut total : Int64
  max_bins : Int32
}

///|
fn DenseStore::new(max_bins : Int32) -> DenseStore {
  { offset: 0, counts: [], total: 0L, max_bins, }
}

///|
fn DenseStore::clone(self : DenseStore) -> DenseStore {
  let copied : Array[Int64] = Array::make(self.counts.length(), 0L)
  for i = 0; i < self.counts.length(); i = i + 1 {
    copied[i] = self.counts[i]
  }
  {
    offset: self.offset,
    counts: copied,
    total: self.total,
    max_bins: self.max_bins,
  }
}

///|
fn DenseStore::add(self : DenseStore, key : Int32, weight : Int64) -> Unit {
  if weight <= 0L {
    return
  }
  if self.counts.length() == 0 {
    self.offset = key
    self.counts = [weight]
    self.total = weight
    return
  }
  let cur_min = self.offset
  let cur_max = self.offset + self.counts.length() - 1
  if key >= cur_min && key <= cur_max {
    self.counts[key - self.offset] = self.counts[key - self.offset] + weight
    self.total = self.total + weight
    return
  }
  let raw_min = if key < cur_min { key } else { cur_min }
  let raw_max = if key > cur_max { key } else { cur_max }
  let span = raw_max - raw_min + 1
  if span <= self.max_bins {
    let next_counts : Array[Int64] = Array::make(span, 0L)
    for i = 0; i < self.counts.length(); i = i + 1 {
      next_counts[cur_min - raw_min + i] = self.counts[i]
    }
    next_counts[key - raw_min] = next_counts[key - raw_min] + weight
    self.offset = raw_min
    self.counts = next_counts
    self.total = self.total + weight
  } else {
    // Collapse lowest indices into new_min to preserve upper tail accuracy in O(max_bins)
    let new_min = raw_max - self.max_bins + 1
    let next_counts : Array[Int64] = Array::make(self.max_bins, 0L)
    for i = 0; i < self.counts.length(); i = i + 1 {
      let idx = cur_min + i
      let target_slot = if idx <= new_min { 0 } else { idx - new_min }
      next_counts[target_slot] = next_counts[target_slot] + self.counts[i]
    }
    let key_slot = if key <= new_min { 0 } else { key - new_min }
    next_counts[key_slot] = next_counts[key_slot] + weight
    self.offset = new_min
    self.counts = next_counts
    self.total = self.total + weight
  }
}

///|
fn DenseStore::merge_into(self : DenseStore, other : DenseStore) -> Unit {
  for i = 0; i < other.counts.length(); i = i + 1 {
    let c = other.counts[i]
    if c > 0L {
      self.add(other.offset + i, c)
    }
  }
}

///|
fn DenseStore::key_at_rank(self : DenseStore, rank : Int64) -> Int32 {
  let mut acc = 0L
  for i = 0; i < self.counts.length(); i = i + 1 {
    acc = acc + self.counts[i]
    if acc > rank {
      return self.offset + i
    }
  }
  self.offset + self.counts.length() - 1
}

///|
/// DDSketch (Masson, Rim & Lee, VLDB 2019):
/// A mergeable quantile sketch providing provable relative-error guarantees.
#derive(Eq, Debug)
pub struct DDSketch {
  alpha : Double
  gamma : Double
  ln_gamma : Double
  min_indexable : Double
  max_bins : Int32
  priv pos_store : DenseStore
  priv neg_store : DenseStore
  priv mut zero_count : Int64
  priv mut count_val : Int64
  priv mut sum_val : Double
  priv mut min_val : Double
  priv mut max_val : Double
}

///|
/// Creates a new `DDSketch` with target relative accuracy `alpha` in (0, 1)
/// and bounded bucket capacity `max_bins` (>= 16).
pub fn DDSketch::new(
  alpha~ : Double = 0.01,
  max_bins~ : Int32 = 2048,
) -> DDSketch {
  let clamped_alpha = if alpha <= 1.0e-6 {
    1.0e-6
  } else if alpha >= 0.99 {
    0.99
  } else {
    alpha
  }
  let clamped_bins = if max_bins < 16 { 16 } else { max_bins }
  let gamma = (1.0 + clamped_alpha) / (1.0 - clamped_alpha)
  let ln_gamma = @math.ln(gamma)
  {
    alpha: clamped_alpha,
    gamma,
    ln_gamma,
    min_indexable: 1.0e-300,
    max_bins: clamped_bins,
    pos_store: DenseStore::new(clamped_bins),
    neg_store: DenseStore::new(clamped_bins),
    zero_count: 0L,
    count_val: 0L,
    sum_val: 0.0,
    min_val: 1.0 / 0.0,
    max_val: -1.0 / 0.0,
  }
}

///|
fn DDSketch::key_of(self : DDSketch, positive_x : Double) -> Int32 {
  @math.ceil(@math.ln(positive_x) / self.ln_gamma).to_int()
}

///|
fn DDSketch::value_of(self : DDSketch, key : Int32) -> Double {
  2.0 * @math.exp(key.to_double() * self.ln_gamma) / (self.gamma + 1.0)
}

///|
/// Inserts a single observation with weight 1. Non-finite values (NaN / Inf) are ignored.
pub fn DDSketch::add(self : DDSketch, value : Double) -> Unit {
  self.add_weighted(value, 1L)
}

///|
/// Inserts an observation with positive integer `weight`.
pub fn DDSketch::add_weighted(
  self : DDSketch,
  value : Double,
  weight : Int64,
) -> Unit {
  if !value.is_finite() || weight <= 0L {
    return
  }
  if self.count_val == 0L {
    self.min_val = value
    self.max_val = value
  } else {
    if value < self.min_val {
      self.min_val = value
    }
    if value > self.max_val {
      self.max_val = value
    }
  }
  self.count_val = self.count_val + weight
  self.sum_val = self.sum_val + value * weight.to_double()
  if value > self.min_indexable {
    self.pos_store.add(self.key_of(value), weight)
  } else if value < -self.min_indexable {
    self.neg_store.add(self.key_of(-value), weight)
  } else {
    self.zero_count = self.zero_count + weight
  }
}

///|
/// Returns total weighted observations recorded.
pub fn DDSketch::count(self : DDSketch) -> Int64 {
  self.count_val
}

///|
/// Returns configured relative accuracy parameter `alpha`.
pub fn DDSketch::relative_accuracy(self : DDSketch) -> Double {
  self.alpha
}

///|
/// Returns exact sum of all inserted observations.
pub fn DDSketch::sum(self : DDSketch) -> Double {
  self.sum_val
}

///|
/// Returns exact arithmetic mean, or `None` if empty.
pub fn DDSketch::mean(self : DDSketch) -> Double? {
  if self.count_val == 0L {
    None
  } else {
    Some(self.sum_val / self.count_val.to_double())
  }
}

///|
/// Returns exact minimum observed value, or `None` if empty.
pub fn DDSketch::min(self : DDSketch) -> Double? {
  if self.count_val == 0L {
    None
  } else {
    Some(self.min_val)
  }
}

///|
/// Returns exact maximum observed value, or `None` if empty.
pub fn DDSketch::max(self : DDSketch) -> Double? {
  if self.count_val == 0L {
    None
  } else {
    Some(self.max_val)
  }
}

///|
/// Estimates the value at quantile `q` in `[0.0, 1.0]`.
/// Returns `None` if the sketch is empty or `q` is outside `[0.0, 1.0]`.
pub fn DDSketch::quantile(self : DDSketch, q : Double) -> Double? {
  if self.count_val == 0L || q.is_nan() || q < 0.0 || q > 1.0 {
    return None
  }
  if q == 0.0 {
    return Some(self.min_val)
  }
  if q == 1.0 {
    return Some(self.max_val)
  }
  let rank_f = q * (self.count_val - 1L).to_double()
  let rank = @math.floor(rank_f).to_int64()
  let neg_total = self.neg_store.total
  if rank < neg_total {
    // Larger negative magnitudes have larger bucket keys and come first in sorted order
    let rev_rank = neg_total - 1L - rank
    let k = self.neg_store.key_at_rank(rev_rank)
    let est = -self.value_of(k)
    return Some(est.clamp(min=self.min_val, max=self.max_val))
  }
  if rank < neg_total + self.zero_count {
    return Some(0.0.clamp(min=self.min_val, max=self.max_val))
  }
  let pos_rank = rank - neg_total - self.zero_count
  let k = self.pos_store.key_at_rank(pos_rank)
  let est = self.value_of(k)
  Some(est.clamp(min=self.min_val, max=self.max_val))
}

///|
/// Estimates cumulative distribution function `P(X <= value)`.
pub fn DDSketch::cdf(self : DDSketch, value : Double) -> Double? {
  if self.count_val == 0L || value.is_nan() {
    return None
  }
  if value < self.min_val {
    return Some(0.0)
  }
  if value >= self.max_val {
    return Some(1.0)
  }
  let mut le_count = 0L
  if value < -self.min_indexable {
    let k = self.key_of(-value)
    // Values <= value correspond to negative magnitudes >= -value (bucket >= k)
    for i = 0; i < self.neg_store.counts.length(); i = i + 1 {
      let bucket_k = self.neg_store.offset + i
      if bucket_k >= k {
        le_count = le_count + self.neg_store.counts[i]
      }
    }
  } else if value <= self.min_indexable {
    le_count = self.neg_store.total +
      (if value >= 0.0 { self.zero_count } else { 0L })
  } else {
    le_count = self.neg_store.total + self.zero_count
    let k = self.key_of(value)
    for i = 0; i < self.pos_store.counts.length(); i = i + 1 {
      let bucket_k = self.pos_store.offset + i
      if bucket_k <= k {
        le_count = le_count + self.pos_store.counts[i]
      }
    }
  }
  Some(le_count.to_double() / self.count_val.to_double())
}

///|
/// Merges two DDSketches with matching configuration into a new sketch without mutating inputs.
pub fn DDSketch::merge(self : DDSketch, other : DDSketch) -> DDSketch {
  if other.count_val == 0L {
    return {
      alpha: self.alpha,
      gamma: self.gamma,
      ln_gamma: self.ln_gamma,
      min_indexable: self.min_indexable,
      max_bins: self.max_bins,
      pos_store: self.pos_store.clone(),
      neg_store: self.neg_store.clone(),
      zero_count: self.zero_count,
      count_val: self.count_val,
      sum_val: self.sum_val,
      min_val: self.min_val,
      max_val: self.max_val,
    }
  }
  if self.count_val == 0L {
    return other.merge(self)
  }
  let out = DDSketch::new(alpha=self.alpha, max_bins=self.max_bins)
  out.pos_store.merge_into(self.pos_store)
  if (self.alpha - other.alpha).abs() <= 1.0e-12 {
    out.pos_store.merge_into(other.pos_store)
    out.neg_store.merge_into(self.neg_store)
    out.neg_store.merge_into(other.neg_store)
  } else {
    // Re-map bucket centers when merging sketches with differing alpha parameters
    out.neg_store.merge_into(self.neg_store)
    for i = 0; i < other.pos_store.counts.length(); i = i + 1 {
      let c = other.pos_store.counts[i]
      if c > 0L {
        let v = other.value_of(other.pos_store.offset + i)
        out.pos_store.add(out.key_of(v), c)
      }
    }
    for i = 0; i < other.neg_store.counts.length(); i = i + 1 {
      let c = other.neg_store.counts[i]
      if c > 0L {
        let v = other.value_of(other.neg_store.offset + i)
        out.neg_store.add(out.key_of(v), c)
      }
    }
  }
  out.zero_count = self.zero_count + other.zero_count
  out.count_val = self.count_val + other.count_val
  out.sum_val = self.sum_val + other.sum_val
  out.min_val = if self.min_val < other.min_val {
    self.min_val
  } else {
    other.min_val
  }
  out.max_val = if self.max_val > other.max_val {
    self.max_val
  } else {
    other.max_val
  }
  out
}

///|
fn push_u32_le(buf : Array[Byte], v : UInt32) -> Unit {
  buf.push((v & 0xFFU).to_byte())
  buf.push(((v >> 8) & 0xFFU).to_byte())
  buf.push(((v >> 16) & 0xFFU).to_byte())
  buf.push(((v >> 24) & 0xFFU).to_byte())
}

///|
fn push_u64_le(buf : Array[Byte], v : UInt64) -> Unit {
  for shift = 0; shift < 64; shift = shift + 8 {
    buf.push(((v >> shift) & 0xFFUL).to_byte())
  }
}

///|
fn read_u32_le(b : Bytes, pos : Int32) -> UInt32 {
  b[pos].to_uint() |
  (b[pos + 1].to_uint() << 8) |
  (b[pos + 2].to_uint() << 16) |
  (b[pos + 3].to_uint() << 24)
}

///|
fn read_u64_le(b : Bytes, pos : Int32) -> UInt64 {
  let mut acc = 0UL
  for i = 0; i < 8; i = i + 1 {
    acc = acc | (b[pos + i].to_uint64() << (i * 8))
  }
  acc
}

///|
/// Encodes the DDSketch into a deterministic little-endian wire format (`DDS1`).
pub fn DDSketch::to_bytes(self : DDSketch) -> Bytes {
  let buf : Array[Byte] = []
  // Magic "DDS1"
  buf.push(b'D')
  buf.push(b'D')
  buf.push(b'S')
  buf.push(b'1')
  push_u64_le(buf, self.alpha.reinterpret_as_uint64())
  push_u32_le(buf, self.max_bins.reinterpret_as_uint())
  push_u64_le(buf, self.zero_count.reinterpret_as_uint64())
  push_u64_le(buf, self.count_val.reinterpret_as_uint64())
  push_u64_le(buf, self.sum_val.reinterpret_as_uint64())
  push_u64_le(buf, self.min_val.reinterpret_as_uint64())
  push_u64_le(buf, self.max_val.reinterpret_as_uint64())
  // pos_store
  push_u32_le(buf, self.pos_store.offset.reinterpret_as_uint())
  push_u32_le(buf, self.pos_store.counts.length().reinterpret_as_uint())
  for i = 0; i < self.pos_store.counts.length(); i = i + 1 {
    push_u64_le(buf, self.pos_store.counts[i].reinterpret_as_uint64())
  }
  // neg_store
  push_u32_le(buf, self.neg_store.offset.reinterpret_as_uint())
  push_u32_le(buf, self.neg_store.counts.length().reinterpret_as_uint())
  for i = 0; i < self.neg_store.counts.length(); i = i + 1 {
    push_u64_le(buf, self.neg_store.counts[i].reinterpret_as_uint64())
  }
  Bytes::from_array(buf)
}

///|
/// Decodes a `DDSketch` from `DDS1` binary wire format, returning `None` on malformed input.
pub fn DDSketch::from_bytes(data : Bytes) -> DDSketch? {
  if data.length() < 72 {
    return None
  }
  if data[0] != b'D' || data[1] != b'D' || data[2] != b'S' || data[3] != b'1' {
    return None
  }
  let alpha = read_u64_le(data, 4).reinterpret_as_double()
  let max_bins = read_u32_le(data, 12).reinterpret_as_int()
  if !alpha.is_finite() || alpha <= 0.0 || alpha >= 1.0 || max_bins < 16 {
    return None
  }
  let zero_count = read_u64_le(data, 16).reinterpret_as_int64()
  let count_val = read_u64_le(data, 24).reinterpret_as_int64()
  let sum_val = read_u64_le(data, 32).reinterpret_as_double()
  let min_val = read_u64_le(data, 40).reinterpret_as_double()
  let max_val = read_u64_le(data, 48).reinterpret_as_double()
  let pos_offset = read_u32_le(data, 56).reinterpret_as_int()
  let pos_len = read_u32_le(data, 60).reinterpret_as_int()
  if pos_len < 0 || pos_len > max_bins || 64 + pos_len * 8 + 8 > data.length() {
    return None
  }
  let sk = DDSketch::new(alpha~, max_bins~)
  sk.pos_store.offset = pos_offset
  sk.pos_store.counts = Array::make(pos_len, 0L)
  let mut pos_total = 0L
  let mut cursor = 64
  for i = 0; i < pos_len; i = i + 1 {
    let c = read_u64_le(data, cursor).reinterpret_as_int64()
    if c < 0L {
      return None
    }
    sk.pos_store.counts[i] = c
    pos_total = pos_total + c
    cursor = cursor + 8
  }
  sk.pos_store.total = pos_total
  let neg_offset = read_u32_le(data, cursor).reinterpret_as_int()
  let neg_len = read_u32_le(data, cursor + 4).reinterpret_as_int()
  cursor = cursor + 8
  if neg_len < 0 || neg_len > max_bins || cursor + neg_len * 8 != data.length() {
    return None
  }
  sk.neg_store.offset = neg_offset
  sk.neg_store.counts = Array::make(neg_len, 0L)
  let mut neg_total = 0L
  for i = 0; i < neg_len; i = i + 1 {
    let c = read_u64_le(data, cursor).reinterpret_as_int64()
    if c < 0L {
      return None
    }
    sk.neg_store.counts[i] = c
    neg_total = neg_total + c
    cursor = cursor + 8
  }
  sk.neg_store.total = neg_total
  if pos_total + neg_total + zero_count != count_val {
    return None
  }
  sk.zero_count = zero_count
  sk.count_val = count_val
  sk.sum_val = sum_val
  sk.min_val = min_val
  sk.max_val = max_val
  Some(sk)
}
