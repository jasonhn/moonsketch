///|
/// SplitMix64 finalizer for uniform 64-bit avalanche across all targets.
fn mix64(z0 : UInt64) -> UInt64 {
  let z1 = (z0 ^ (z0 >> 30)) * 0xBF58476D1CE4E5B9UL
  let z2 = (z1 ^ (z1 >> 27)) * 0x94D049BB133111EBUL
  z2 ^ (z2 >> 31)
}

///|
/// Deterministic 64-bit FNV-1a + SplitMix64 finalizer over raw bytes.
pub fn hash_bytes64(data : Bytes) -> UInt64 {
  let mut h = 0xCBF29CE484222325UL
  for i = 0; i < data.length(); i = i + 1 {
    h = (h ^ data[i].to_uint64()) * 0x100000001B3UL
  }
  mix64(h)
}

///|
/// Deterministic 64-bit hash over UTF-16 code units of a `String`.
pub fn hash_string64(s : String) -> UInt64 {
  let mut h = 0xCBF29CE484222325UL
  for i = 0; i < s.length(); i = i + 1 {
    let code = s[i].to_int().reinterpret_as_uint().to_uint64()
    h = (h ^ (code & 0xFFUL)) * 0x100000001B3UL
    h = (h ^ ((code >> 8) & 0xFFUL)) * 0x100000001B3UL
  }
  mix64(h)
}

///|
/// Ertl (2017) auxiliary series `sigma(x)` for small-cardinality Poisson correction.
fn ertl_sigma(x0 : Double) -> Double {
  if x0 == 1.0 {
    return 1.0 / 0.0
  }
  let mut x = x0
  let mut y = 1.0
  let mut z = x0
  while true {
    x = x * x
    let z_prev = z
    z = z + x * y
    y = y + y
    if z_prev == z {
      return z
    }
  }
  z
}

///|
/// Ertl (2017) auxiliary series `tau(x)` for large-cardinality saturation correction.
fn ertl_tau(x0 : Double) -> Double {
  if x0 == 0.0 || x0 == 1.0 {
    return 0.0
  }
  let mut x = x0
  let mut y = 1.0
  let mut z = 1.0 - x0
  while true {
    x = x.sqrt()
    let z_prev = z
    y = y * 0.5
    let d = 1.0 - x
    z = z - d * d * y
    if z_prev == z {
      return z / 3.0
    }
  }
  z / 3.0
}

///|
/// HyperLogLog cardinality estimator using Otmar Ertl's (2017) unified unbiased
/// Poisson FGRA estimator (`arXiv:1702.01284`), eliminating threshold discontinuities
/// and lookup tables from `N = 1` up to `2^64`.
#derive(Eq, Debug)
pub struct HyperLogLog {
  precision : Int32
  num_registers : Int32
  priv registers : Array[Byte]
}

///|
/// Creates a new `HyperLogLog` sketch with precision `p` in `[4, 16]` (default `12` -> `4096` bytes).
pub fn HyperLogLog::new(precision~ : Int32 = 12) -> HyperLogLog {
  let p = if precision < 4 {
    4
  } else if precision > 16 {
    16
  } else {
    precision
  }
  let m = 1 << p
  { precision: p, num_registers: m, registers: Array::make(m, b'\x00'), }
}

///|
/// Records a pre-hashed 64-bit value directly.
pub fn HyperLogLog::add_hash(self : HyperLogLog, hash : UInt64) -> Unit {
  let p = self.precision
  let idx = (hash >> (64 - p)).to_int()
  // Sentinel bit at (p - 1) caps leading-zero run to (64 - p + 1) without branching
  let w = (hash << p) | (1UL << (p - 1))
  let rho = (w.clz() + 1).to_byte()
  if rho > self.registers[idx] {
    self.registers[idx] = rho
  }
}

///|
/// Hashes and records a `UInt64` element.
pub fn HyperLogLog::add_uint64(self : HyperLogLog, value : UInt64) -> Unit {
  self.add_hash(mix64(value ^ 0x9E3779B97F4A7C15UL))
}

///|
/// Hashes and records an `Int64` element.
pub fn HyperLogLog::add_int64(self : HyperLogLog, value : Int64) -> Unit {
  self.add_uint64(value.reinterpret_as_uint64())
}

///|
/// Hashes and records a `Bytes` slice.
pub fn HyperLogLog::add_bytes(self : HyperLogLog, value : Bytes) -> Unit {
  self.add_hash(hash_bytes64(value))
}

///|
/// Hashes and records a `String` element.
pub fn HyperLogLog::add_string(self : HyperLogLog, value : String) -> Unit {
  self.add_hash(hash_string64(value))
}

///|
/// Estimates distinct element count using Ertl's (2017) improved FGRA algorithm.
pub fn HyperLogLog::estimate(self : HyperLogLog) -> Double {
  let p = self.precision
  let m = self.num_registers
  let mf = m.to_double()
  let q = 64 - p
  let hist : Array[Int32] = Array::make(q + 2, 0)
  for i = 0; i < m; i = i + 1 {
    let r = self.registers[i].to_int()
    if r <= q + 1 {
      hist[r] = hist[r] + 1
    }
  }
  if hist[0] == m {
    return 0.0
  }
  let mut z = mf * ertl_tau(1.0 - hist[q + 1].to_double() / mf)
  for k = q; k >= 1; k = k - 1 {
    z = (z + hist[k].to_double()) * 0.5
  }
  z = z + mf * ertl_sigma(hist[0].to_double() / mf)
  // alpha_inf = 1 / (2 * ln(2)) = 0.7213475204444817
  0.7213475204444817 * mf * mf / z
}

///|
/// Estimates distinct cardinality rounded to nearest `Int64`.
pub fn HyperLogLog::count(self : HyperLogLog) -> Int64 {
  self.estimate().round().to_int64()
}

///|
/// Theoretical relative standard error (~`1.04 / sqrt(m)`).
pub fn HyperLogLog::relative_error(self : HyperLogLog) -> Double {
  1.04 / self.num_registers.to_double().sqrt()
}

///|
/// Merges two HyperLogLog sketches of identical precision via register-wise maximum.
pub fn HyperLogLog::merge(
  self : HyperLogLog,
  other : HyperLogLog,
) -> HyperLogLog? {
  if self.precision != other.precision {
    return None
  }
  let out = HyperLogLog::new(precision=self.precision)
  for i = 0; i < self.num_registers; i = i + 1 {
    let a = self.registers[i]
    let b = other.registers[i]
    out.registers[i] = if a >= b { a } else { b }
  }
  Some(out)
}

///|
/// Estimates Jaccard similarity `|A ∩ B| / |A ∪ B|` in `[0.0, 1.0]` via inclusion-exclusion.
pub fn HyperLogLog::jaccard(self : HyperLogLog, other : HyperLogLog) -> Double? {
  match self.merge(other) {
    None => None
    Some(union_sk) => {
      let cu = union_sk.estimate()
      if cu <= 0.0 {
        Some(1.0)
      } else {
        let ca = self.estimate()
        let cb = other.estimate()
        let inter = ca + cb - cu
        Some((inter / cu).clamp(min=0.0, max=1.0))
      }
    }
  }
}

///|
/// Serializes the HyperLogLog into `5 + 2^p` bytes (`HLL1` header + precision byte + raw registers).
pub fn HyperLogLog::to_bytes(self : HyperLogLog) -> Bytes {
  let m = self.num_registers
  let buf : Array[Byte] = Array(capacity=5 + m)
  buf.push(b'H')
  buf.push(b'L')
  buf.push(b'L')
  buf.push(b'1')
  buf.push(self.precision.to_byte())
  for i = 0; i < m; i = i + 1 {
    buf.push(self.registers[i])
  }
  Bytes::from_array(buf)
}

///|
/// Deserializes a `HyperLogLog` from `HLL1` binary wire format.
pub fn HyperLogLog::from_bytes(data : Bytes) -> HyperLogLog? {
  if data.length() < 21 {
    return None
  }
  if data[0] != b'H' || data[1] != b'L' || data[2] != b'L' || data[3] != b'1' {
    return None
  }
  let p = data[4].to_int()
  if p < 4 || p > 16 {
    return None
  }
  let m = 1 << p
  if data.length() != 5 + m {
    return None
  }
  let max_rho = (64 - p + 1).to_byte()
  let hll = HyperLogLog::new(precision=p)
  for i = 0; i < m; i = i + 1 {
    let r = data[5 + i]
    if r > max_rho {
      return None
    }
    hll.registers[i] = r
  }
  Some(hll)
}
