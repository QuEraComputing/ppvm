# TFIM performance comparisons

Run the noisy transverse-field Ising circuit:

```bash
cargo bench -p ppvm-pauli-sum-2 --bench tfim -- tfim/noisy
```

Omit `-- tfim/noisy` to include the two noiseless controls. All cases start from
Z on qubit 16 of a 32-qubit periodic chain. Each propagation step applies
Rx(0.3) on every site, then Rzz(0.2) on every bond (including 31–0).
The noisy case then applies depolarize1(0.01) and amplitude_damping(0.01)
on each site. These are **Heisenberg propagation order**, not forward circuit
order. Truncation happens explicitly once per step, never between gates.

| Case | Steps | Coefficient threshold |
| --- | ---: | ---: |
| noiseless_12_layers | 12 | 1e-7 |
| noiseless_16_layers | 16 | 1e-8 |
| noisy_16_layers | 16 | 1e-7 |

Each timed iteration builds a fresh observable and runs the complete circuit,
including truncation and disposal of the result. No readout is included.
These parameters match the earlier scratch benchmarks; their roughly 25k,
300k, and 238k final term counts are descriptive, not performance assertions.

## Comparing revisions

Use this same benchmark source and Criterion version in both checkouts. If
the baseline predates this benchmark, copy `benches/tfim.rs` into it and add
the Criterion dev-dependency and `[[bench]]` declaration from this crate's
manifest. An older API (including a PR 204 checkout) may require adapting
construction and trait imports; preserve the operations, truncation schedule,
and parameters above, and verify final coefficients agree before comparing.
This benchmark does not automatically fetch or adapt PR 204.

Run from each checkout, using a shared absolute target directory so Criterion
can find the saved baseline (run builds sequentially):

```bash
# In the baseline checkout:
CARGO_TARGET_DIR=/tmp/ppvm-tfim-default cargo bench -p ppvm-pauli-sum-2 --bench tfim -- --save-baseline baseline
# In the candidate checkout:
CARGO_TARGET_DIR=/tmp/ppvm-tfim-default cargo bench -p ppvm-pauli-sum-2 --bench tfim -- --baseline baseline
```

Repeat in three interleaved baseline/candidate rounds, saving each round's
output separately. Record both commit IDs, dirty patches, CPU, and `rustc -Vv`.
Run on an otherwise idle machine; do not benchmark both checkouts concurrently.
Negative runtime changes mean faster; positive changes mean slower.

For the separate loop-aligned comparison, repeat both commands with
`RUSTFLAGS="-C llvm-args=-align-loops=64"` and
`CARGO_TARGET_DIR=/tmp/ppvm-tfim-aligned`. Default means no additional
compiler flags. Alignment is a code-layout sensitivity check, not a different
circuit. Compare like builds only. The earlier PR percentages are observations
on one machine, not expected results or pass/fail thresholds.
