///|
/// A weighted centroid `(mean, weight)` inside a `TDigest`.
#derive(Eq, Debug)
pub struct Centroid {
  mean : Double
  weight : Double
}

///|
/// Merging T-Digest (Dunning & Ertl, 2019) using the `k_1` arcsine scale function
/// for high-accuracy extreme tail quantiles (`p0.01`, `p0.99`, `p0.999`).
#derive(Eq, Debug)
pub struct TDigest {
  compression : Double
  priv mut centroids : Array[Centroid]
  priv mut buffer : Array[Centroid]
  priv mut total_weight : Double
  priv mut sum_val : Double
  priv mut min_val : Double
  priv mut max_val : Double
  priv buffer_cap : Int32
}

///|
/// Creates a new `TDigest` with `compression` parameter `delta` (default `100.0`, minimum `10.0`).
pub fn TDigest::new(compression~ : Double = 100.0) -> TDigest {
  let c = if !compression.is_finite() || compression < 10.0 {
    10.0
  } else {
    compression
  }
  let cap = @math.ceil(c * 8.0).to_int()
  {
    compression: c,
    centroids: [],
    buffer: [],
    total_weight: 0.0,
    sum_val: 0.0,
    min_val: 1.0 / 0.0,
    max_val: -1.0 / 0.0,
    buffer_cap: if cap < 64 {
      64
    } else {
      cap
    },
  }
}

///|
fn k1_scale(q : Double, delta : Double) -> Double {
  let clamped = q.clamp(min=0.0, max=1.0)
  delta / (2.0 * @math.PI) * @math.asin(2.0 * clamped - 1.0)
}

///|
fn k1_inverse(k : Double, delta : Double) -> Double {
  let half_delta = delta * 0.5
  if k <= -half_delta {
    0.0
  } else if k >= half_delta {
    1.0
  } else {
    (@math.sin(2.0 * @math.PI * k / delta) + 1.0) * 0.5
  }
}

///|
/// Flushes buffered observations and merges centroids under the `k_1` scale budget.
pub fn TDigest::compress(self : TDigest) -> Unit {
  if self.buffer.length() == 0 {
    return
  }
  let all : Array[Centroid] = Array(
    capacity=self.centroids.length() + self.buffer.length(),
  )
  for c in self.centroids {
    all.push(c)
  }
  for b in self.buffer {
    all.push(b)
  }
  self.buffer = []
  if all.length() <= 1 {
    self.centroids = all
    return
  }
  all.sort_by(fn(a, b) { a.mean.compare(b.mean) })
  let total = self.total_weight
  let merged : Array[Centroid] = []
  let mut cur_mean = all[0].mean
  let mut cur_weight = all[0].weight
  let mut w_so_far = 0.0
  let mut q_limit = k1_inverse(
    k1_scale(0.0, self.compression) + 1.0,
    self.compression,
  )

  for i = 1; i < all.length(); i = i + 1 {
    let item = all[i]
    let proposed_w = cur_weight + item.weight
    let q_next = (w_so_far + proposed_w) / total
    if q_next <= q_limit {
      cur_mean = cur_mean + (item.mean - cur_mean) * (item.weight / proposed_w)
      cur_weight = proposed_w
    } else {
      merged.push({ mean: cur_mean, weight: cur_weight, })
      w_so_far = w_so_far + cur_weight
      let k_left = k1_scale(w_so_far / total, self.compression)
      q_limit = k1_inverse(k_left + 1.0, self.compression)
      cur_mean = item.mean
      cur_weight = item.weight
    }
  }
  merged.push({ mean: cur_mean, weight: cur_weight, })
  self.centroids = merged
}

///|
/// Inserts a single observation with weight `1.0`.
pub fn TDigest::add(self : TDigest, value : Double) -> Unit {
  self.add_weighted(value, 1.0)
}

///|
/// Inserts an observation with positive finite `weight`.
pub fn TDigest::add_weighted(
  self : TDigest,
  value : Double,
  weight : Double,
) -> Unit {
  if !value.is_finite() || !weight.is_finite() || weight <= 0.0 {
    return
  }
  if self.total_weight == 0.0 {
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
  self.total_weight = self.total_weight + weight
  self.sum_val = self.sum_val + value * weight
  self.buffer.push({ mean: value, weight, })
  if self.buffer.length() >= self.buffer_cap {
    self.compress()
  }
}

///|
/// Returns total accumulated sample weight.
pub fn TDigest::count(self : TDigest) -> Double {
  self.total_weight
}

///|
/// Returns exact weighted sum of all inserted observations.
pub fn TDigest::sum(self : TDigest) -> Double {
  self.sum_val
}

///|
/// Returns exact weighted arithmetic mean, or `None` if empty.
pub fn TDigest::mean(self : TDigest) -> Double? {
  if self.total_weight == 0.0 {
    None
  } else {
    Some(self.sum_val / self.total_weight)
  }
}

///|
/// Returns exact minimum value observed, or `None` if empty.
pub fn TDigest::min(self : TDigest) -> Double? {
  if self.total_weight == 0.0 {
    None
  } else {
    Some(self.min_val)
  }
}

///|
/// Returns exact maximum value observed, or `None` if empty.
pub fn TDigest::max(self : TDigest) -> Double? {
  if self.total_weight == 0.0 {
    None
  } else {
    Some(self.max_val)
  }
}

///|
/// Flushes buffered points and returns active centroid count.
pub fn TDigest::centroid_count(self : TDigest) -> Int32 {
  self.compress()
  self.centroids.length()
}

///|
/// Estimates quantile `q` in `[0.0, 1.0]` via piecewise-linear centroid interpolation.
pub fn TDigest::quantile(self : TDigest, q : Double) -> Double? {
  if self.total_weight == 0.0 || q.is_nan() || q < 0.0 || q > 1.0 {
    return None
  }
  self.compress()
  let n = self.centroids.length()
  if n == 0 {
    return None
  }
  if n == 1 {
    return Some(self.centroids[0].mean)
  }
  if q <= 0.0 {
    return Some(self.min_val)
  }
  if q >= 1.0 {
    return Some(self.max_val)
  }
  let index = q * self.total_weight
  let first = self.centroids[0]
  if index < first.weight * 0.5 {
    if first.weight <= 1.0 {
      return Some(self.min_val)
    }
    let frac = index / (first.weight * 0.5)
    return Some(self.min_val + frac * (first.mean - self.min_val))
  }
  let last = self.centroids[n - 1]
  if index > self.total_weight - last.weight * 0.5 {
    if last.weight <= 1.0 {
      return Some(self.max_val)
    }
    let rem = self.total_weight - index
    let frac = rem / (last.weight * 0.5)
    return Some(self.max_val - frac * (self.max_val - last.mean))
  }
  let mut weight_so_far = first.weight * 0.5
  for i = 0; i < n - 1; i = i + 1 {
    let left = self.centroids[i]
    let right = self.centroids[i + 1]
    let dw = (left.weight + right.weight) * 0.5
    if weight_so_far + dw >= index {
      let z = if dw > 0.0 { (index - weight_so_far) / dw } else { 0.5 }
      let est = left.mean + z * (right.mean - left.mean)
      return Some(est.clamp(min=self.min_val, max=self.max_val))
    }
    weight_so_far = weight_so_far + dw
  }
  Some(self.max_val)
}

///|
/// Estimates cumulative distribution function `P(X <= x)`.
pub fn TDigest::cdf(self : TDigest, x : Double) -> Double? {
  if self.total_weight == 0.0 || x.is_nan() {
    return None
  }
  self.compress()
  let n = self.centroids.length()
  if n == 0 {
    return None
  }
  if x < self.min_val {
    return Some(0.0)
  }
  if x >= self.max_val {
    return Some(1.0)
  }
  if n == 1 {
    return Some(0.5)
  }
  let first = self.centroids[0]
  if x < first.mean {
    if first.mean == self.min_val {
      return Some(first.weight * 0.5 / self.total_weight)
    }
    let frac = (x - self.min_val) / (first.mean - self.min_val)
    return Some(
      (frac * first.weight * 0.5 / self.total_weight).clamp(min=0.0, max=1.0),
    )
  }
  let last = self.centroids[n - 1]
  if x > last.mean {
    if self.max_val == last.mean {
      return Some(1.0)
    }
    let frac = (self.max_val - x) / (self.max_val - last.mean)
    let tail = frac * last.weight * 0.5
    return Some(
      ((self.total_weight - tail) / self.total_weight).clamp(min=0.0, max=1.0),
    )
  }
  let mut weight_so_far = first.weight * 0.5
  for i = 0; i < n - 1; i = i + 1 {
    let left = self.centroids[i]
    let right = self.centroids[i + 1]
    let dw = (left.weight + right.weight) * 0.5
    if x <= right.mean {
      let z = if right.mean > left.mean {
        (x - left.mean) / (right.mean - left.mean)
      } else {
        0.5
      }
      return Some(
        ((weight_so_far + z * dw) / self.total_weight).clamp(min=0.0, max=1.0),
      )
    }
    weight_so_far = weight_so_far + dw
  }
  Some(1.0)
}

///|
/// Computes trimmed mean over quantile interval `[low_q, high_q]` (e.g. `0.05` to `0.95`).
pub fn TDigest::trimmed_mean(
  self : TDigest,
  low_q : Double,
  high_q : Double,
) -> Double? {
  if self.total_weight == 0.0 ||
    low_q.is_nan() ||
    high_q.is_nan() ||
    low_q < 0.0 ||
    high_q > 1.0 ||
    low_q >= high_q {
    return None
  }
  self.compress()
  let lo_w = low_q * self.total_weight
  let hi_w = high_q * self.total_weight
  let mut cur_w = 0.0
  let mut weighted_sum = 0.0
  let mut kept_w = 0.0
  for c in self.centroids {
    let next_w = cur_w + c.weight
    let overlap_start = if cur_w > lo_w { cur_w } else { lo_w }
    let overlap_end = if next_w < hi_w { next_w } else { hi_w }
    if overlap_end > overlap_start {
      let w = overlap_end - overlap_start
      weighted_sum = weighted_sum + c.mean * w
      kept_w = kept_w + w
    }
    cur_w = next_w
  }
  if kept_w <= 0.0 {
    None
  } else {
    Some(weighted_sum / kept_w)
  }
}

///|
/// Merges two `TDigest` instances into a new compressed `TDigest`.
pub fn TDigest::merge(self : TDigest, other : TDigest) -> TDigest {
  self.compress()
  other.compress()
  let target_comp = if self.compression > other.compression {
    self.compression
  } else {
    other.compression
  }
  let out = TDigest::new(compression=target_comp)
  if self.total_weight == 0.0 && other.total_weight == 0.0 {
    return out
  }
  for c in self.centroids {
    out.buffer.push(c)
  }
  for c in other.centroids {
    out.buffer.push(c)
  }
  out.total_weight = self.total_weight + other.total_weight
  out.sum_val = self.sum_val + other.sum_val
  if self.total_weight == 0.0 {
    out.min_val = other.min_val
    out.max_val = other.max_val
  } else if other.total_weight == 0.0 {
    out.min_val = self.min_val
    out.max_val = self.max_val
  } else {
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
  }
  out.compress()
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
/// Serializes compressed `TDigest` into deterministic binary wire format (`TDG1`).
pub fn TDigest::to_bytes(self : TDigest) -> Bytes {
  self.compress()
  let buf : Array[Byte] = []
  buf.push(b'T')
  buf.push(b'D')
  buf.push(b'G')
  buf.push(b'1')
  push_u64_le(buf, self.compression.reinterpret_as_uint64())
  push_u64_le(buf, self.total_weight.reinterpret_as_uint64())
  push_u64_le(buf, self.sum_val.reinterpret_as_uint64())
  push_u64_le(buf, self.min_val.reinterpret_as_uint64())
  push_u64_le(buf, self.max_val.reinterpret_as_uint64())
  push_u32_le(buf, self.centroids.length().reinterpret_as_uint())
  for c in self.centroids {
    push_u64_le(buf, c.mean.reinterpret_as_uint64())
    push_u64_le(buf, c.weight.reinterpret_as_uint64())
  }
  Bytes::from_array(buf)
}

///|
/// Deserializes a `TDigest` from `TDG1` wire bytes, returning `None` on invalid input.
pub fn TDigest::from_bytes(data : Bytes) -> TDigest? {
  if data.length() < 48 {
    return None
  }
  if data[0] != b'T' || data[1] != b'D' || data[2] != b'G' || data[3] != b'1' {
    return None
  }
  let compression = read_u64_le(data, 4).reinterpret_as_double()
  let total_weight = read_u64_le(data, 12).reinterpret_as_double()
  let sum_val = read_u64_le(data, 20).reinterpret_as_double()
  let min_val = read_u64_le(data, 28).reinterpret_as_double()
  let max_val = read_u64_le(data, 36).reinterpret_as_double()
  let n = read_u32_le(data, 44).reinterpret_as_int()
  if !compression.is_finite() ||
    compression < 10.0 ||
    n < 0 ||
    48 + n * 16 != data.length() {
    return None
  }
  let td = TDigest::new(compression~)
  let cs : Array[Centroid] = Array(capacity=n)
  let mut cursor = 48
  for i = 0; i < n; i = i + 1 {
    let m = read_u64_le(data, cursor).reinterpret_as_double()
    let w = read_u64_le(data, cursor + 8).reinterpret_as_double()
    if !m.is_finite() || !w.is_finite() || w <= 0.0 {
      return None
    }
    cs.push({ mean: m, weight: w, })
    cursor = cursor + 16
  }
  td.centroids = cs
  td.total_weight = total_weight
  td.sum_val = sum_val
  td.min_val = min_val
  td.max_val = max_val
  Some(td)
}
