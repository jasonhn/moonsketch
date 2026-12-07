///|
test "space saving heavy hitters error bounds and distributed merge" {
  let s1 = @topk.SpaceSaving::new(capacity=10)
  let s2 = @topk.SpaceSaving::new(capacity=10)
  // Heavy hitter "/api/v1/chat" = 500, "/api/v1/embed" = 300, plus 200 long-tail noise routes
  s1.add_weighted("/api/v1/chat", 280L)
  s2.add_weighted("/api/v1/chat", 220L)
  s1.add_weighted("/api/v1/embed", 150L)
  s2.add_weighted("/api/v1/embed", 150L)
  for i = 0; i < 100; i = i + 1 {
    s1.add("/noise/a/\{i}")
    s2.add("/noise/b/\{i}")
  }
  let merged = s1.merge(s2)
  assert_eq(merged.total_count(), 1000L)

  let top2 = merged.top(2)
  assert_eq(top2[0].key, "/api/v1/chat")
  assert_true(top2[0].lower_bound() <= 500L && 500L <= top2[0].count)
  assert_eq(top2[1].key, "/api/v1/embed")
  assert_true(top2[1].lower_bound() <= 300L && 300L <= top2[1].count)

  // Support >= 20% (200 hits) must recover both heavy routes without false positives
  let hh = merged.heavy_hitters(0.20)
  assert_eq(hh.length(), 2)
  assert_eq(hh[0].key, "/api/v1/chat")
  assert_eq(hh[1].key, "/api/v1/embed")
}
