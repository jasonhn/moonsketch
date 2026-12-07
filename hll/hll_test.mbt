///|
test "hyperloglog cardinality accuracy duplicates and merge" {
  let h1 = @hll.HyperLogLog::new(precision=12)
  let h2 = @hll.HyperLogLog::new(precision=12)
  // Insert 10,000 unique items with heavy overlap & duplicates
  for i = 0; i < 6000; i = i + 1 {
    h1.add_string("user:\{i}")
    h1.add_string("user:\{i}") // duplicate must not inflate cardinality
  }
  for i = 4000; i < 10000; i = i + 1 {
    h2.add_string("user:\{i}")
  }
  let est1 = h1.estimate()
  assert_true((est1 - 6000.0).abs() / 6000.0 < 0.04)

  let union_hll = h1.merge(h2).unwrap()
  let union_est = union_hll.estimate()
  assert_true((union_est - 10000.0).abs() / 10000.0 < 0.04)

  // True Jaccard = |4000..5999| / |0..9999| = 2000 / 10000 = 0.20
  let jac = h1.jaccard(h2).unwrap()
  assert_true((jac - 0.20).abs() < 0.05)

  // Wire roundtrip
  let wire = union_hll.to_bytes()
  assert_eq(wire.length(), 5 + 4096)
  let restored = @hll.HyperLogLog::from_bytes(wire).unwrap()
  assert_eq(restored, union_hll)
}
