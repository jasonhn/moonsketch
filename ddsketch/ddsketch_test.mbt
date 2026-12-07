///|
test "ddsketch provable relative accuracy across multi-magnitude stream" {
  let alpha = 0.01
  let sk = @ddsketch.DDSketch::new(alpha~, max_bins=2048)
  let exact : Array[Double] = []
  // Span 5 orders of magnitude (0.1 ms to 10,000 ms tail latencies)
  for i = 1; i <= 2000; i = i + 1 {
    let v = if i <= 1800 {
      i.to_double() * 0.1
    } else {
      (i - 1800).to_double() * 50.0
    }
    sk.add(v)
    exact.push(v)
  }
  exact.sort()
  assert_eq(sk.count(), 2000L)
  let qs = [0.1, 0.25, 0.5, 0.75, 0.9, 0.95, 0.99, 0.999]
  for q in qs {
    let idx = (q * 1999.0).floor().to_int()
    let truth = exact[idx]
    let est = sk.quantile(q).unwrap()
    let rel_err = (est - truth).abs() / truth
    assert_true(rel_err <= alpha + 1.0e-9)
  }
}

///|
test "ddsketch negatives zeros collapsing merge and wire codec" {
  let a = @ddsketch.DDSketch::new(alpha=0.02, max_bins=64)
  let b = @ddsketch.DDSketch::new(alpha=0.02, max_bins=64)
  for i = -200; i <= 200; i = i + 1 {
    let v = i.to_double() * 1.5
    if i % 2 == 0 {
      a.add(v)
    } else {
      b.add(v)
    }
  }
  // Commutative & associative merge
  let m1 = a.merge(b)
  let m2 = b.merge(a)
  assert_eq(m1.count(), 401L)
  assert_eq(m1, m2)
  assert_eq(m1.min(), Some(-300.0))
  assert_eq(m1.max(), Some(300.0))
  assert_true(m1.quantile(0.5).unwrap().abs() <= 2.0)
  assert_true((m1.cdf(0.0).unwrap() - 0.5).abs() < 0.02)

  // Binary roundtrip
  let wire = m1.to_bytes()
  let decoded = @ddsketch.DDSketch::from_bytes(wire).unwrap()
  assert_eq(decoded, m1)
  assert_eq(@ddsketch.DDSketch::from_bytes(b"bad"), None)
}
