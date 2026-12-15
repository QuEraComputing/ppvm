// SPDX-FileCopyrightText: 2026 The PPVM Authors
// SPDX-License-Identifier: Apache-2.0

//! End-to-end circuits, one per propagation regime, in Heisenberg order:
//!
//! | row                          | regime                                              | terms |
//! |------------------------------|-----------------------------------------------------|------:|
//! | `trotter/tfim`               | rotations, 32q periodic, truncate per layer         | 299k  |
//! | `trotter/tfim_weight`        | `tfim` with `MaxPauliWeight(10)` on top             | 226k  |
//! | `trotter/heisenberg`         | `rxx`/`ryy`/`rzz`, truncate after **every gate**    | 143k  |
//! | `trotter/lossy`              | `LossyPauliSum`, loss per site, `MaxLossWeight(2)`  |  36k  |
//! | `random-circuit/clifford_t`  | Clifford+T brickwork, **no truncation**: pure growth | 1.2M |
//! | `trotter-noise/none`         | `tfim` at the noisy rows' threshold (1e-7): control  | 158k  |
//! | `trotter-noise/depolarize`   | + depolarizing per site                             | 111k  |
//! | `trotter-noise/damping`      | + amplitude damping per site                        | 368k  |
//! | `trotter-noise/both`         | + both                                              | 238k  |
//! | `trotter-scaling/{64..4096}` | `tfim` on every 4th word-storage tier               |  44k  |
//! | `word-storage/{64..4096}`    | `tfim` on 64 qubits, only the word storage grows    |  44k  |
//!
//! In `trotter-scaling` the light cone never wraps, so the operator is the same
//! at every width; only the word size and the gate count (×4 per step) change.
//! `word-storage` holds the circuit fixed, isolating the word-size cost.
//!
//! Each iteration builds the observable, runs the circuit and one readout.
//! Results are not checked here; correctness is the library tests' job.

mod common;

use common::{Rng, configure, site_word};
use criterion::{
    BenchmarkGroup, Criterion, SamplingMode, criterion_group, criterion_main, measurement::WallTime,
};
use ppvm_pauli_sum_2::{
    CoefficientThreshold, CombinedPolicy, HashMapStore, LossyPauliSum, MaxLossWeight,
    MaxPauliWeight, NoPolicy, Pattern, PauliSum, PauliWord, Policy, Sum,
};
use ppvm_pauli_word_2::PauliStorage;
use ppvm_traits_2::{
    AmplitudeDamping, Clifford, Depolarizing, LossChannel, RotationOne, RotationTwo, TGate,
};
use std::hint::black_box;

/// `(term count, readout)`.
type Result = (usize, f64);

const fn threshold(threshold: f64) -> CoefficientThreshold {
    CoefficientThreshold { threshold }
}

/// `layers` TFIM Trotter layers on a periodic chain — `RX(0.3)` on every site,
/// `RZZ(0.2)` on every bond, then `channel` on every site — truncating after
/// each layer.
fn trotterize<T: RotationOne<f64> + RotationTwo<f64>>(
    sum: &mut T,
    n: usize,
    layers: usize,
    channel: impl Fn(&mut T, usize),
    truncate: impl Fn(&mut T),
) {
    for _ in 0..layers {
        (0..n).for_each(|q| sum.rx(q, 0.3));
        (0..n).for_each(|q| sum.rzz(q, (q + 1) % n, 0.2));
        (0..n).for_each(|q| channel(sum, q));
        truncate(sum);
    }
}

/// TFIM from `Z` on the centre site, on `A`-backed words, with depolarizing
/// probability `p` and damping rate `gamma` per site (skipped when zero);
/// `⟨0…0|O|0…0⟩`.
fn tfim<A: PauliStorage, P: Policy<PauliWord<A>, f64>>(
    n: usize,
    layers: usize,
    policy: P,
    (p, gamma): (f64, f64),
) -> Result {
    let mut sum = Sum::<HashMapStore<PauliWord<A>, f64>, P>::with_policy(n, policy);
    sum += (site_word(n, n / 2, 'Z').as_str(), 1.0);
    let noise = |s: &mut Sum<_, _>, q| {
        if p > 0.0 {
            s.depolarize1(q, p);
        }
        if gamma > 0.0 {
            s.amplitude_damping(q, gamma);
        }
    };
    trotterize(&mut sum, n, layers, noise, Sum::truncate);
    (sum.len(), sum.trace(&Pattern::zero_state(n)))
}

fn lossy() -> Result {
    const N: usize = 32;
    let policy = CombinedPolicy(threshold(1e-8), MaxLossWeight(2));
    let mut sum = LossyPauliSum::with_policy(N, policy);
    sum += (site_word(N, N / 2, 'Z').as_str(), 1.0);
    let loss = |s: &mut LossyPauliSum<f64, _>, q| s.loss_channel(q, 0.01);
    trotterize(&mut sum, N, 14, loss, Sum::truncate);
    (sum.len(), sum.trace(&Pattern::zero_state(N)))
}

/// Heisenberg chain truncated after every gate (the PR 204 cross-library rule);
/// autocorrelator of `Z_0`.
fn heisenberg() -> Result {
    const N: usize = 16;
    let z0 = PauliWord::from(site_word(N, 0, 'Z').as_str());
    let mut sum = PauliSum::with_policy(N, threshold(1e-5));
    sum += (z0, 1.0);
    for _ in 0..8 {
        for q in 0..N - 1 {
            for gate in [PauliSum::rxx, PauliSum::ryy, PauliSum::rzz] {
                gate(&mut sum, q, q + 1, 0.2);
                sum.truncate();
            }
        }
        for q in 0..N {
            sum.rz(q, 0.2);
            sum.truncate();
        }
    }
    (sum.len(), sum.get(&z0).unwrap_or(0.0))
}

/// Random single-qubit Clifford layers, a CNOT brickwork, and two `T` gates
/// inside the light cone per layer; nothing is ever truncated.
fn clifford_t() -> Result {
    const N: usize = 64;
    let mut rng = Rng::new(7);
    let mut sum = PauliSum::<f64, NoPolicy>::new(N);
    sum += (site_word(N, N / 2, 'Z').as_str(), 1.0);
    for layer in 0..24 {
        for q in 0..N {
            [PauliSum::h, PauliSum::s, PauliSum::sqrt_x][rng.below(3)](&mut sum, q);
        }
        for q in (layer % 2..N - 1).step_by(2) {
            sum.cnot(q, q + 1);
        }
        sum.t(N / 2 - 4 + rng.below(8));
        sum.t(N / 2 - 4 + rng.below(8));
    }
    (sum.len(), sum.trace(&Pattern::zero_state(N)))
}

fn bench(g: &mut BenchmarkGroup<WallTime>, id: &str, run: impl Fn() -> Result) {
    g.bench_function(id, |b| b.iter(|| black_box(run())));
}

/// Iterations take 0.05-5 s: few samples, no growing batches.
fn slow_group<'a>(c: &'a mut Criterion, name: &str) -> BenchmarkGroup<'a, WallTime> {
    let mut g = c.benchmark_group(name);
    g.sample_size(10).sampling_mode(SamplingMode::Flat);
    g
}

fn bench_circuits(c: &mut Criterion) {
    const CLEAN: (f64, f64) = (0.0, 0.0);
    let t = threshold;
    let weight = CombinedPolicy(t(1e-8), MaxPauliWeight(10));
    let mut g = slow_group(c, "trotter");
    bench(&mut g, "tfim", || tfim::<u64, _>(32, 16, t(1e-8), CLEAN));
    bench(&mut g, "tfim_weight", || {
        tfim::<u64, _>(32, 16, weight, CLEAN)
    });
    bench(&mut g, "heisenberg", heisenberg);
    bench(&mut g, "lossy", lossy);
    g.finish();

    let mut g = slow_group(c, "trotter-noise");
    for (id, noise) in [
        ("none", CLEAN),
        ("depolarize", (0.01, 0.0)),
        ("damping", (0.0, 0.01)),
        ("both", (0.01, 0.01)),
    ] {
        bench(&mut g, id, || tfim::<u64, _>(32, 16, t(1e-7), noise));
    }
    g.finish();

    let mut g = slow_group(c, "random-circuit");
    bench(&mut g, "clifford_t", clifford_t);
    g.finish();

    let s = t(1e-8);
    let mut g = slow_group(c, "trotter-scaling");
    bench(&mut g, "64", || tfim::<u64, _>(64, 12, s, CLEAN));
    bench(&mut g, "256", || tfim::<[u64; 4], _>(256, 12, s, CLEAN));
    bench(&mut g, "1024", || tfim::<[u64; 16], _>(1024, 12, s, CLEAN));
    bench(&mut g, "4096", || tfim::<[u64; 64], _>(4096, 12, s, CLEAN));
    g.finish();

    let mut g = slow_group(c, "word-storage");
    bench(&mut g, "64", || tfim::<u64, _>(64, 12, s, CLEAN));
    bench(&mut g, "256", || tfim::<[u64; 4], _>(64, 12, s, CLEAN));
    bench(&mut g, "1024", || tfim::<[u64; 16], _>(64, 12, s, CLEAN));
    bench(&mut g, "4096", || tfim::<[u64; 64], _>(64, 12, s, CLEAN));
    g.finish();
}

criterion_group! {
    name = benches;
    config = configure();
    targets = bench_circuits
}
criterion_main!(benches);
