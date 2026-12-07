///|
fn main {
  let edge_ap = @lib.TelemetryWindow::new(alpha=0.01, hll_precision=12)
  let edge_us = @lib.TelemetryWindow::new(alpha=0.01, hll_precision=12)
  let edge_eu = @lib.TelemetryWindow::new(alpha=0.01, hll_precision=12)

  for i = 1; i <= 4000; i = i + 1 {
    let route = if i % 10 == 0 {
      "/api/v1/rerank"
    } else if i % 3 == 0 {
      "/api/v1/embeddings"
    } else {
      "/api/v1/chat/completions"
    }
    let base_lat = (i % 120 + 8).to_double()
    let spike = if i % 200 == 0 { 850.0 } else { 0.0 }
    edge_ap.record(route, "u-\{i % 1500}", base_lat + spike)
    edge_us.record(route, "u-\{(i + 800) % 2200}", base_lat * 1.15 + spike)
    edge_eu.record(route, "u-\{(i + 1600) % 3000}", base_lat * 0.95 + spike)
  }

  let wire_dd_bytes = edge_ap.latency_dd.to_bytes().length() +
    edge_us.latency_dd.to_bytes().length() +
    edge_eu.latency_dd.to_bytes().length()
  let wire_td_bytes = edge_ap.latency_td.to_bytes().length() +
    edge_us.latency_td.to_bytes().length() +
    edge_eu.latency_td.to_bytes().length()

  let global = edge_ap.merge(edge_us).unwrap().merge(edge_eu).unwrap()
  let snap = global.snapshot(top_n=3)

  println("=== MoonSketch Distributed Edge Telemetry Demo ===")
  println("Merged Shards     : 3 regions (ap-east, us-west, eu-central)")
  println("Total Requests    : \{snap.request_count}")
  println("Estimated Actors  : \{snap.unique_actors} (true distinct = 3000)")
  println("Latency p50 (ms)  : \{snap.p50_ms.unwrap()}")
  println("Latency p95 (ms)  : \{snap.p95_ms.unwrap()}")
  println("Latency p99 (ms)  : \{snap.p99_ms.unwrap()}")
  println("Trimmed Mean (ms) : \{snap.trimmed_mean_ms.unwrap()}")
  println(
    "Wire Payload Size : DDS1=\{wire_dd_bytes}B, TDG1=\{wire_td_bytes}B (vs 96,000B raw f64)",
  )
  println("Top Routes        :")
  for item in snap.top_routes {
    println(
      "  - \{item.key}: est=\{item.count}, guaranteed_lb=\{item.lower_bound()}",
    )
  }
}
