// SPDX-FileCopyrightText: 2026 The PPVM Authors
// SPDX-License-Identifier: Apache-2.0

use criterion::{Criterion, SamplingMode, criterion_group, criterion_main};
use ppvm_pauli_sum_2::{CoefficientThreshold, PauliSum};
use ppvm_traits_2::{AmplitudeDamping, Depolarizing, RotationOne, RotationTwo};
use std::{hint::black_box, time::Duration};

type Sum = PauliSum<f64, CoefficientThreshold>;
const QUBITS: usize = 32;

fn propagate(layers: usize, threshold: f64, noisy: bool) -> Sum {
    let mut sum = Sum::with_policy(QUBITS, CoefficientThreshold { threshold });
    let mut observable = "I".repeat(QUBITS);
    observable.replace_range(QUBITS / 2..QUBITS / 2 + 1, "Z");
    sum += (observable.as_str(), 1.0);

    // Heisenberg propagation order, matching the earlier comparison harness.
    // Periodic boundary conditions include the (31, 0) ZZ interaction.
    for _ in 0..layers {
        for q in 0..QUBITS {
            sum.rx(q, 0.3);
        }
        for q in 0..QUBITS {
            sum.rzz(q, (q + 1) % QUBITS, 0.2);
        }
        if noisy {
            for q in 0..QUBITS {
                sum.depolarize1(q, 0.01);
                sum.amplitude_damping(q, 0.01);
            }
        }
        sum.truncate();
    }
    sum
}

fn benchmarks(c: &mut Criterion) {
    let mut group = c.benchmark_group("tfim");
    // The largest circuit takes seconds: avoid Criterion's increasing batch sizes.
    group.sample_size(10);
    group.sampling_mode(SamplingMode::Flat);
    group.warm_up_time(Duration::from_secs(3));
    group.measurement_time(Duration::from_secs(30));
    for (name, layers, threshold, noisy) in [
        ("noiseless_12_layers", 12, 1e-7, false),
        ("noiseless_16_layers", 16, 1e-8, false),
        ("noisy_16_layers", 16, 1e-7, true),
    ] {
        group.bench_function(name, |b| {
            b.iter(|| black_box(propagate(layers, threshold, noisy)));
        });
    }
    group.finish();
}

criterion_group!(benches, benchmarks);
criterion_main!(benches);
