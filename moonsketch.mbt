///|
/// Creates a new `DDSketch` with provable relative accuracy `alpha`.
pub fn new_ddsketch(
  alpha~ : Double = 0.01,
  max_bins~ : Int32 = 2048,
) -> @ddsketch.DDSketch {
  @ddsketch.DDSketch::new(alpha~, max_bins~)
}

///|
/// Creates a new Merging `TDigest` with `compression` factor `delta`.
pub fn new_tdigest(compression~ : Double = 100.0) -> @tdigest.TDigest {
  @tdigest.TDigest::new(compression~)
}

///|
/// Creates a new Ertl-2017 `HyperLogLog` cardinality sketch with `precision` in `[4, 16]`.
pub fn new_hll(precision~ : Int32 = 12) -> @hll.HyperLogLog {
  @hll.HyperLogLog::new(precision~)
}

///|
/// Creates a new deterministic `SpaceSaving` heavy-hitter tracker.
pub fn new_space_saving(capacity~ : Int32 = 32) -> @topk.SpaceSaving {
  @topk.SpaceSaving::new(capacity~)
}

///|
/// Point-in-time aggregated metrics extracted from a `TelemetryWindow`.
#derive(Eq, Debug)
pub struct TelemetrySnapshot {
  request_count : Int64
  unique_actors : Int64
  p50_ms : Double?
  p95_ms : Double?
  p99_ms : Double?
  trimmed_mean_ms : Double?
  top_routes : Array[@topk.HeavyHitter]
}

///|
/// Unified mergeable edge-telemetry sketch combining:
/// - `DDSketch` for guaranteed-relative-error latency quantiles,
/// - `TDigest` for outlier-resistant trimmed mean,
/// - `HyperLogLog` for unique actor/trace cardinality, and
/// - `SpaceSaving` for heavy-hitter endpoint attribution.
#derive(Eq, Debug)
pub struct TelemetryWindow {
  latency_dd : @ddsketch.DDSketch
  latency_td : @tdigest.TDigest
  actors_hll : @hll.HyperLogLog
  routes_topk : @topk.SpaceSaving
}

///|
/// Creates a new `TelemetryWindow` with sensible production defaults.
pub fn TelemetryWindow::new(
  alpha~ : Double = 0.01,
  tdigest_compression~ : Double = 100.0,
  hll_precision~ : Int32 = 12,
  topk_capacity~ : Int32 = 32,
) -> TelemetryWindow {
  {
    latency_dd: @ddsketch.DDSketch::new(alpha~),
    latency_td: @tdigest.TDigest::new(compression=tdigest_compression),
    actors_hll: @hll.HyperLogLog::new(precision=hll_precision),
    routes_topk: @topk.SpaceSaving::new(capacity=topk_capacity),
  }
}

///|
/// Records a single request event `(route, actor_id, latency_ms)`.
pub fn TelemetryWindow::record(
  self : TelemetryWindow,
  route : String,
  actor_id : String,
  latency_ms : Double,
) -> Unit {
  self.latency_dd.add(latency_ms)
  self.latency_td.add(latency_ms)
  self.actors_hll.add_string(actor_id)
  self.routes_topk.add(route)
}

///|
/// Merges two distributed `TelemetryWindow` instances (e.g. across edge nodes or time shards).
pub fn TelemetryWindow::merge(
  self : TelemetryWindow,
  other : TelemetryWindow,
) -> TelemetryWindow? {
  match self.actors_hll.merge(other.actors_hll) {
    None => None
    Some(merged_hll) =>
      Some({
        latency_dd: self.latency_dd.merge(other.latency_dd),
        latency_td: self.latency_td.merge(other.latency_td),
        actors_hll: merged_hll,
        routes_topk: self.routes_topk.merge(other.routes_topk),
      })
  }
}

///|
/// Extracts an aggregated `TelemetrySnapshot` with `top_n` hottest routes.
pub fn TelemetryWindow::snapshot(
  self : TelemetryWindow,
  top_n~ : Int32 = 5,
) -> TelemetrySnapshot {
  {
    request_count: self.latency_dd.count(),
    unique_actors: self.actors_hll.count(),
    p50_ms: self.latency_dd.quantile(0.50),
    p95_ms: self.latency_dd.quantile(0.95),
    p99_ms: self.latency_dd.quantile(0.99),
    trimmed_mean_ms: self.latency_td.trimmed_mean(0.05, 0.95),
    top_routes: self.routes_topk.top(top_n),
  }
}
