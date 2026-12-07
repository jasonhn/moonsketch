///|
test "telemetry window end-to-end multi-shard merge" {
  let shard_a = @moonsketch.TelemetryWindow::new()
  let shard_b = @moonsketch.TelemetryWindow::new()
  for i = 1; i <= 500; i = i + 1 {
    let route = if i % 5 == 0 {
      "/v1/embeddings"
    } else {
      "/v1/chat/completions"
    }
    shard_a.record(route, "tenant-\{i % 200}", i.to_double() * 0.5)
    shard_b.record(
      route,
      "tenant-\{(i + 100) % 250}",
      i.to_double() * 0.5 + 10.0,
    )
  }
  let global = shard_a.merge(shard_b).unwrap()
  let snap = global.snapshot(top_n=2)
  assert_eq(snap.request_count, 1000L)
  // True unique tenants: union of 0..199 and 0..249 = 250
  assert_true((snap.unique_actors - 250L).abs() <= 12L)
  assert_eq(snap.top_routes[0].key, "/v1/chat/completions")
  assert_eq(snap.top_routes[0].count, 800L)
  assert_true(snap.p99_ms.unwrap() > snap.p50_ms.unwrap())
  assert_true(snap.trimmed_mean_ms.unwrap() > 0.0)
}

///|
test "edge cases empty sketches non-finite inputs and mismatched merges" {
  let dd = @moonsketch.new_ddsketch()
  dd.add(0.0 / 0.0) // NaN ignored
  dd.add(1.0 / 0.0) // +Inf ignored
  assert_eq(dd.count(), 0L)
  assert_eq(dd.quantile(0.5), None)
  assert_eq(dd.mean(), None)

  let td = @moonsketch.new_tdigest()
  td.add(-1.0 / 0.0)
  assert_eq(td.count(), 0.0)
  assert_eq(td.quantile(0.95), None)
  td.add(42.0)
  assert_eq(td.quantile(0.5), Some(42.0))

  let h10 = @moonsketch.new_hll(precision=10)
  let h12 = @moonsketch.new_hll(precision=12)
  assert_eq(h10.count(), 0L)
  assert_eq(h10.merge(h12), None)

  let ss = @moonsketch.new_space_saving(capacity=4)
  assert_eq(ss.query("missing"), None)
  assert_eq(ss.top(3).length(), 0)
}
