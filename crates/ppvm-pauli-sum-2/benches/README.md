# `ppvm-pauli-sum-2` benchmarks

Laid out like the other crates' benches; each target's `//!` header says what
it measures.

| Target | Question | Rows |
| --- | --- | --- |
| `micro` | Which storage primitive moved? | 30 ops × {1024, 65536} terms, plus word-level `key_mul`, a balanced sum product and pattern enumeration |
| `circuits` | Does it matter end to end? | `trotter/*` (incl. weight-truncated), `trotter-noise/{none,depolarize,damping,both}`, `random-circuit/clifford_t`, `trotter-scaling/{64,256,1024,4096}` (width and gate count grow), `word-storage/{64,256,1024,4096}` (64 qubits, only the word grows) |

A `micro` row that moves while no circuit does is off the critical path.
Benches don't check results; correctness is covered by the library tests.

```bash
cargo bench -p ppvm-pauli-sum-2                                  # all, ~8 min
cargo bench -p ppvm-pauli-sum-2 --bench micro -- rotations/      # filter (regex)
cargo bench -p ppvm-pauli-sum-2 --bench circuits -- --test       # smoke test (one iteration each)
```

## Comparing revisions

Build the same bench source in both checkouts (copy `benches/` over if the
base predates it) and use Criterion baselines with a shared target dir:

```bash
cargo bench -p ppvm-pauli-sum-2 -- --save-baseline base   # base revision
cargo bench -p ppvm-pauli-sum-2 -- --baseline base        # candidate
```

Run on an idle machine, one checkout at a time. Treat ±3% from one run as
noise; confirm larger moves by alternating base/candidate at least twice. If
the *unchanged* side's absolute time shifts between builds, suspect code
layout: rebuild both with `RUSTFLAGS="-C llvm-args=-align-loops=64"` and
compare again. Quote commits, CPU and `rustc -V` alongside numbers.

Add rows only for a new store primitive (`micro`) or a regime no existing
end-to-end row covers — not for every new public method.
