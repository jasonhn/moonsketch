# MoonSketch (`jasonhn/moonsketch`)

[![CI](https://github.com/jasonhn/moonsketch/actions/workflows/stable_check.yml/badge.svg)](https://github.com/jasonhn/moonsketch/actions/workflows/stable_check.yml)

**MoonSketch** is a pure-MoonBit, zero-FFI streaming data sketch library and CLI toolkit for high-throughput observability, distributed databases, Wasm edge telemetry, and AI inference profiling. Every sketch compiles cleanly across **`wasm-gc`**, **`wasm`**, **`js`**, and **`native`** targets with deterministic little-endian binary wire serialization.

> **中文简介**：`moonsketch` 是纯 MoonBit 实现的零外部依赖流式概率数据结构与遥测聚合库，涵盖 **DDSketch**（具备严格相对误差上界保证的分位数草图）、**Merging T-Digest**（基于 $k_1 = \arcsin$ 尺度函数的尾部分位数与截尾均值草图）、**Ertl-2017 HyperLogLog**（无阈值跳变、零查表的全量程无偏基数估计器）以及 **Space-Saving**（确定性重频项 Top-K 追踪器），内置紧凑二进制跨节点传输编码（`DDS1` / `TDG1` / `HLL1`），支持分布式边缘节点无损合并。

---

## Core Sketches & Guarantees

| Package | Algorithm & Reference | Primary Use Case | Mathematical Guarantee & Wire Codec |
| :--- | :--- | :--- | :--- |
| `jasonhn/moonsketch/ddsketch` | **Collapsing DDSketch** (Masson, Rim & Lee, *VLDB 2019*) | Multi-order-of-magnitude tail latency (`p50`–`p99.9`) | Provable $\|\hat{q} - q\| \le \alpha \|q\|$ on non-collapsed buckets; `DDS1` wire format |
| `jasonhn/moonsketch/tdigest` | **Merging T-Digest** (Dunning & Ertl, *2019*) | Continuous quantiles, CDF & outlier-resistant `trimmed_mean` | $k_1(q) = \frac{\delta}{2\pi}\arcsin(2q-1)$ sharp extreme tails; `TDG1` wire format |
| `jasonhn/moonsketch/hll` | **Improved HyperLogLog** (Otmar Ertl, *arXiv:1702.01284*) | Distinct user/trace cardinality & Jaccard set similarity | Unified Poisson FGRA estimator ($\sigma \approx 1.04/\sqrt{m}$), `HLL1` wire format |
| `jasonhn/moonsketch/topk` | **Space-Saving** (Metwally, Agrawal & El Abbadi, *ICDT 2005*) | Hot API route / tenant heavy-hitter attribution | Deterministic bound `count - error <= f(x) <= count` |
| `jasonhn/moonsketch` | **`TelemetryWindow`** unified facade | Single-call distributed edge metrics aggregation | Associative & commutative shard merging |

---

## Verified Quickstart (`mbt check`)

```mbt check
///|
test "quickstart: distributed edge telemetry aggregation" {
  let shard_1 = @moonsketch.TelemetryWindow::new(alpha=0.01, hll_precision=12)
  let shard_2 = @moonsketch.TelemetryWindow::new(alpha=0.01, hll_precision=12)

  for i = 1; i <= 200; i = i + 1 {
    shard_1.record("/v1/chat", "user-\{i}", i.to_double())
    shard_2.record("/v1/chat", "user-\{i + 100}", i.to_double() * 2.0)
  }

  let merged = shard_1.merge(shard_2).unwrap()
  let snap = merged.snapshot(top_n=1)
  assert_eq(snap.request_count, 400L)
  assert_eq(snap.top_routes[0].key, "/v1/chat")
  assert_true((snap.unique_actors - 300L).abs() <= 15L)

  // Deterministic wire serialization round-trip
  let payload = merged.latency_dd.to_bytes()
  let decoded = @ddsketch.DDSketch::from_bytes(payload)
  assert_eq(decoded, Some(merged.latency_dd))
}
```

---

## Reproducible Build, Multi-Target Tests & Demo

```bash
# Type-check with zero warnings allowed
moon check --deny-warn

# Execute full test suite + doctests across wasm, wasm-gc, js, and native
moon test --target all
moon test --target all --release

# Run the 3-region distributed edge telemetry showcase
moon run cmd/main
```

---

## Architecture & Engineering Boundaries

1. **Zero FFI & Cross-Target Determinism**: Uses pure MoonBit `UInt64` SplitMix64 + FNV-1a hashing and IEEE-754 bit reinterpretation (`reinterpret_as_uint64` / `reinterpret_as_double`), producing byte-for-byte identical wire payloads on WebAssembly, JavaScript, and Native backends.
2. **Bounded Memory Under Adversarial Streams**:
   - `DDSketch` collapses lowest-index buckets when dynamic range exceeds `max_bins`, preserving `p95` / `p99` / `p99.9` upper-tail SLA accuracy in strictly $O(\text{max\_bins})$ space.
   - `TDigest` amortizes insertions in a bounded buffer before single-pass $k_1$ centroid merging.
   - `SpaceSaving` tracks top heavy hitters in $O(K)$ space while exposing exact worst-case eviction error (`HeavyHitter::lower_bound()`).
3. **Defensive Wire Decoding**: Every `from_bytes` parser validates magic headers (`DDS1`, `TDG1`, `HLL1`), payload byte lengths, parameter bounds, and invariant checksums, returning `Option` (`None` on truncated or corrupted bytes) without panicking.

## License

Apache-2.0
