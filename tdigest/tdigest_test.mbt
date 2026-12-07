///|
test "tdigest uniform and tail accuracy with bounded centroids" {
  let td = @tdigest.TDigest::new(compression=120.0)
  for i = 1; i <= 5000; i = i + 1 {
    td.add(i.to_double())
  }
  assert_eq(td.count(), 5000.0)
  assert_eq(td.min(), Some(1.0))
  assert_eq(td.max(), Some(5000.0))
  assert_true(td.centroid_count() < 200)

  // Extreme tails (p0.01, p0.99, p0.999) should be ultra-sharp under k1 arcsine scale
  let p01 = td.quantile(0.01).unwrap()
  let p50 = td.quantile(0.50).unwrap()
  let p99 = td.quantile(0.99).unwrap()
  let p999 = td.quantile(0.999).unwrap()
  assert_true((p01 - 50.5).abs() < 5.0)
  assert_true((p50 - 2500.5).abs() < 25.0)
  assert_true((p99 - 4950.5).abs() < 5.0)
  assert_true((p999 - 4995.5).abs() < 2.0)

  // CDF inverse consistency
  let c50 = td.cdf(2500.5).unwrap()
  assert_true((c50 - 0.5).abs() < 0.01)
}

///|
test "tdigest trimmed mean merge and TDG1 wire roundtrip" {
  let left = @tdigest.TDigest::new(compression=100.0)
  let right = @tdigest.TDigest::new(compression=100.0)
  for i = 1; i <= 1000; i = i + 1 {
    if i % 2 == 0 {
      left.add(100.0)
    } else {
      right.add(100.0)
    }
  }
  // Inject huge outliers at both ends (1% low, 1% high)
  for i = 0; i < 5; i = i + 1 {
    left.add(-100000.0)
    right.add(500000.0)
  }
  let merged = left.merge(right)
  let tm = merged.trimmed_mean(0.05, 0.95).unwrap()
  assert_true((tm - 100.0).abs() < 1.0e-6)

  let bytes = merged.to_bytes()
  let restored = @tdigest.TDigest::from_bytes(bytes).unwrap()
  assert_eq(restored, merged)
  assert_eq(@tdigest.TDigest::from_bytes(b"TDG0"), None)
}
