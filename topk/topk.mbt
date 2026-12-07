///|
/// A heavy-hitter entry tracked by `SpaceSaving`, satisfying:
/// `lower_bound() <= true_frequency <= count`.
#derive(Eq, Debug)
pub struct HeavyHitter {
  key : String
  count : Int64
  error : Int64
}

///|
/// Guaranteed lower bound `count - error` on true stream frequency.
pub fn HeavyHitter::lower_bound(self : HeavyHitter) -> Int64 {
  let lb = self.count - self.error
  if lb < 0L {
    0L
  } else {
    lb
  }
}

///|
/// Space-Saving deterministic heavy-hitter sketch (Metwally, Agrawal & El Abbadi, ICDT 2005).
/// Guarantees every item with true frequency `> total_count / capacity` is retained.
#derive(Eq, Debug)
pub struct SpaceSaving {
  capacity : Int32
  priv mut total_val : Int64
  priv entries : Array[HeavyHitter]
}

///|
/// Creates a `SpaceSaving` sketch tracking up to `capacity` (`>= 2`) keys.
pub fn SpaceSaving::new(capacity~ : Int32 = 32) -> SpaceSaving {
  let cap = if capacity < 2 { 2 } else { capacity }
  { capacity: cap, total_val: 0L, entries: Array(capacity=cap), }
}

///|
/// Records a single occurrence of `key`.
pub fn SpaceSaving::add(self : SpaceSaving, key : String) -> Unit {
  self.add_weighted(key, 1L)
}

///|
/// Records `weight` occurrences (`> 0`) of `key`.
pub fn SpaceSaving::add_weighted(
  self : SpaceSaving,
  key : String,
  weight : Int64,
) -> Unit {
  if weight <= 0L {
    return
  }
  self.total_val = self.total_val + weight
  for i = 0; i < self.entries.length(); i = i + 1 {
    if self.entries[i].key == key {
      let cur = self.entries[i]
      self.entries[i] = { key, count: cur.count + weight, error: cur.error, }
      return
    }
  }
  if self.entries.length() < self.capacity {
    self.entries.push({ key, count: weight, error: 0L, })
    return
  }
  // Evict counter with minimum estimated count, setting error = min_count
  let mut min_idx = 0
  let mut min_cnt = self.entries[0].count
  for i = 1; i < self.entries.length(); i = i + 1 {
    if self.entries[i].count < min_cnt {
      min_cnt = self.entries[i].count
      min_idx = i
    }
  }
  self.entries[min_idx] = { key, count: min_cnt + weight, error: min_cnt, }
}

///|
/// Total weighted occurrences observed across the stream.
pub fn SpaceSaving::total_count(self : SpaceSaving) -> Int64 {
  self.total_val
}

///|
/// Maximum possible frequency overestimate `floor(total_count / capacity)`.
pub fn SpaceSaving::max_error_bound(self : SpaceSaving) -> Int64 {
  self.total_val / self.capacity.to_int64()
}

///|
/// Queries estimated `(count, error)` for `key`, or `None` if not currently tracked.
pub fn SpaceSaving::query(self : SpaceSaving, key : String) -> HeavyHitter? {
  for e in self.entries {
    if e.key == key {
      return Some(e)
    }
  }
  None
}

///|
/// Returns top `k` tracked keys sorted by descending `count` (ties broken lexicographically).
pub fn SpaceSaving::top(self : SpaceSaving, k : Int32) -> Array[HeavyHitter] {
  if k <= 0 || self.entries.length() == 0 {
    return []
  }
  let sorted : Array[HeavyHitter] = Array(capacity=self.entries.length())
  for e in self.entries {
    sorted.push(e)
  }
  sorted.sort_by(fn(a, b) {
    if a.count != b.count {
      b.count.compare(a.count)
    } else {
      a.key.compare(b.key)
    }
  })
  let take = if k < sorted.length() { k } else { sorted.length() }
  let out : Array[HeavyHitter] = Array(capacity=take)
  for i = 0; i < take; i = i + 1 {
    out.push(sorted[i])
  }
  out
}

///|
/// Returns all items whose **guaranteed lower bound** meets `support * total_count`.
pub fn SpaceSaving::heavy_hitters(
  self : SpaceSaving,
  min_support : Double,
) -> Array[HeavyHitter] {
  if self.total_val == 0L || min_support <= 0.0 || min_support > 1.0 {
    return []
  }
  let threshold = (min_support * self.total_val.to_double()).ceil().to_int64()
  let all = self.top(self.entries.length())
  let out : Array[HeavyHitter] = []
  for item in all {
    if item.lower_bound() >= threshold {
      out.push(item)
    }
  }
  out
}

///|
/// Algebraic summary merge (Berinde et al.) preserving upper/lower frequency bounds.
pub fn SpaceSaving::merge(
  self : SpaceSaving,
  other : SpaceSaving,
) -> SpaceSaving {
  let cap = if self.capacity >= other.capacity {
    self.capacity
  } else {
    other.capacity
  }
  let min_self = if self.entries.length() < self.capacity {
    0L
  } else {
    let mut m = self.entries[0].count
    for e in self.entries {
      if e.count < m {
        m = e.count
      }
    }
    m
  }
  let min_other = if other.entries.length() < other.capacity {
    0L
  } else {
    let mut m = other.entries[0].count
    for e in other.entries {
      if e.count < m {
        m = e.count
      }
    }
    m
  }

  let combined : Array[HeavyHitter] = []
  for a in self.entries {
    let mut matched = false
    for b in other.entries {
      if a.key == b.key {
        combined.push({
          key: a.key,
          count: a.count + b.count,
          error: a.error + b.error,
        })
        matched = true
        break
      }
    }
    if !matched {
      combined.push({
        key: a.key,
        count: a.count + min_other,
        error: a.error + min_other,
      })
    }
  }
  for b in other.entries {
    let mut seen = false
    for a in self.entries {
      if a.key == b.key {
        seen = true
        break
      }
    }
    if !seen {
      combined.push({
        key: b.key,
        count: b.count + min_self,
        error: b.error + min_self,
      })
    }
  }
  combined.sort_by(fn(a, b) {
    if a.count != b.count {
      b.count.compare(a.count)
    } else {
      a.key.compare(b.key)
    }
  })
  let out = SpaceSaving::new(capacity=cap)
  out.total_val = self.total_val + other.total_val
  let limit = if cap < combined.length() { cap } else { combined.length() }
  for i = 0; i < limit; i = i + 1 {
    out.entries.push(combined[i])
  }
  out
}
