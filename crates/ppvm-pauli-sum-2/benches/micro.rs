// SPDX-FileCopyrightText: 2026 The PPVM Authors
// SPDX-License-Identifier: Apache-2.0

//! Per-operation cost, one row per storage primitive so a regression points at
//! the kernel that caused it:
//!
//! | rows                                             | primitive                  |
//! |--------------------------------------------------|----------------------------|
//! | `clifford/{h,s,cnot,h_many}`                     | `RekeyBijective`           |
//! | `clifford/{sqrt_x,cz}`                           | `RekeyBijective`, generic `Phased` conjugation |
//! | `clifford/z`                                     | `SignFlipByKey`            |
//! | `rotations/{rz,rzz,r}`, `noise/amplitude_damping` | `BranchInPlace`           |
//! | `loss/{loss_channel,correlated}` (`LossyPauliSum`) | `BranchInPlace` on lossy words |
//! | `noise/{depolarize1,depolarize2}`                | `UpdateCoefficients`       |
//! | `truncation/{threshold,weight,preserved}`        | `Retain` via `Policy` (+ preserved-key lookups) |
//! | `algebra/{from_terms,add_assign}`                | `Accumulate`               |
//! | `algebra/apply_rekey`                            | `ApplyProducer` (vs `clifford/h`) |
//! | `product/{mul_word,mul_sum_x8,mul_sum_x8_in_place}` | `Multiply[InPlace]` (`Complex<f64>`) |
//! | `readout/trace_{zero,fixed,parsed}`              | `trace`: zero-state fast path, general matcher |
//! | `readout/{get,overlap,project_z}`                | lookups, pairwise scan, `Projection` |
//!
//! These run at `1024` distinct terms (cache-resident) and `65536` (memory-bound),
//! reporting throughput per input term. The support is synthetic: local words
//! on 64 qubits covering the centre site the gates act on, with log-uniform
//! coefficients in `[1e-8, 1]`. Inputs are cloned outside the timed region.
//!
//! Fixed-size rows: `product/mul_sum_square/256` (balanced 256 × 256),
//! `pauli-word/key_mul/{64,1024}` (the Pauli-string product inside every
//! multiplication, per word width), and `pattern/enumerate`.

mod common;

use common::{Rng, configure, site_word};
use criterion::{
    BatchSize, BenchmarkGroup, BenchmarkId, Criterion, Throughput, criterion_group, criterion_main,
    measurement::WallTime,
};
use num::Complex;
use ppvm_pauli_sum_2::{
    CoefficientThreshold, LossyPauliSum, LossyPauliWord, MaxPauliWeight, Pattern, PauliPattern,
    PauliSum, PauliWord, RekeyProducer, SiteSet,
};
use ppvm_pauli_word_2::PauliStorage;
use ppvm_traits_2::{
    AmplitudeDamping, Clifford, CliffordBatch, CorrelatedLossChannel, Depolarizing, Depolarizing2,
    KeyProduct, LossChannel, Projection, RotXY, RotationOne, RotationTwo,
};
use std::{collections::HashSet, hint::black_box};

type Sum = PauliSum<f64, CoefficientThreshold>;
type CSum = PauliSum<Complex<f64>>;

const N: usize = 64;
const CENTRE: usize = N / 2;
/// Drops roughly half of the coefficients.
const THRESHOLD: CoefficientThreshold = CoefficientThreshold { threshold: 1e-4 };

/// A window of 1..=16 random non-identity sites covering `CENTRE`.
fn local_word(rng: &mut Rng) -> PauliWord {
    let width = 1 + rng.below(16);
    let start = CENTRE + 1 - width + rng.below(width);
    let word: String = (0..N)
        .map(|q| match (start..start + width).contains(&q) {
            true => ['X', 'Y', 'Z'][rng.below(3)],
            false => 'I',
        })
        .collect();
    PauliWord::from(word.as_str())
}

/// `n_terms` distinct local words, like a propagated local observable, with
/// magnitudes log-uniform in `[1e-8, 1]` and random sign.
fn local_terms(n_terms: usize, seed: u64) -> Vec<(PauliWord, f64)> {
    let mut rng = Rng::new(seed);
    let mut seen = HashSet::new();
    let mut terms = Vec::with_capacity(n_terms);
    while terms.len() < n_terms {
        let word = local_word(&mut rng);
        if seen.insert(word) {
            let magnitude = 10f64.powf(-8.0 * (rng.next() >> 11) as f64 / (1u64 << 53) as f64);
            let sign = if rng.next() & 1 == 0 { 1.0 } else { -1.0 };
            terms.push((word, sign * magnitude));
        }
    }
    terms
}

fn state(n_terms: usize, seed: u64) -> Sum {
    Sum::from_terms_with_policy(N, THRESHOLD, local_terms(n_terms, seed))
}

fn complex_state(n_terms: usize, seed: u64) -> CSum {
    let terms = local_terms(n_terms, seed)
        .into_iter()
        .map(|(w, c)| (w, Complex::new(c, 0.0)));
    CSum::from_terms(N, terms)
}

/// `local_terms` with the centre site lost in every 4th term and its right
/// neighbour in the next: in the Heisenberg picture loss branches only from
/// lost keys.
fn lossy_state(n_terms: usize, seed: u64) -> LossyPauliSum<f64, CoefficientThreshold> {
    let terms = local_terms(n_terms, seed)
        .into_iter()
        .enumerate()
        .map(|(i, (w, c))| {
            let mut w: Vec<char> = w.to_string().chars().collect();
            if i % 4 < 2 {
                w[CENTRE + i % 4] = 'L';
            }
            (LossyPauliWord::from(w.into_iter().collect::<String>()), c)
        });
    LossyPauliSum::from_terms_with_policy(N, THRESHOLD, terms)
}

/// A group whose throughput is `len` elements.
fn group<'a>(c: &'a mut Criterion, name: &str, len: usize) -> BenchmarkGroup<'a, WallTime> {
    let mut g = c.benchmark_group(name);
    g.throughput(Throughput::Elements(len as u64));
    g
}

/// Times `op` on a fresh clone of `input`; the clone and the drop are untimed.
fn bench_mut<T: Clone>(
    g: &mut BenchmarkGroup<WallTime>,
    id: BenchmarkId,
    input: &T,
    mut op: impl FnMut(&mut T),
) {
    g.bench_function(id, |b| {
        b.iter_batched_ref(
            || input.clone(),
            |s| op(black_box(s)),
            BatchSize::LargeInput,
        )
    });
}

/// Times `f` on shared inputs.
fn bench_ref<R>(g: &mut BenchmarkGroup<WallTime>, id: BenchmarkId, mut f: impl FnMut() -> R) {
    g.bench_function(id, |b| b.iter(|| black_box(f())));
}

fn bench_sized(c: &mut Criterion) {
    let layer: Vec<usize> = (CENTRE - 8..CENTRE + 8).collect();
    let x = PauliWord::from(site_word(N, CENTRE, 'X').as_str());
    let small = complex_state(8, 3);
    let zero = Pattern::zero_state(N);
    // ⟨0…0+0…0|: forces the general matcher, as a fixed and a parsed pattern.
    let mut sites = vec![SiteSet::I | SiteSet::Z; N];
    sites[CENTRE] = SiteSet::I | SiteSet::X;
    let fixed = Pattern::from(sites);
    let parsed = PauliPattern::parse(format!("Z?{{{CENTRE}}}X?{{1}}Z?*")).unwrap();

    for n in [1 << 10, 1 << 16] {
        let (s, other, cs) = (state(n, 1), state(n, 2), complex_state(n, 1));
        let weighted = PauliSum::from_terms_with_policy(N, MaxPauliWeight(8), s.iter());
        // A small preserved set, as when pinning an observable's own keys.
        let preserved = s.clone().preserving(s.iter().step_by(64).map(|(k, _)| k));
        let lossy = lossy_state(n, 1);
        let terms: Vec<_> = s.iter().collect();
        // Interleaved hits (from `s`) and misses (from `other`).
        let probes: Vec<PauliWord> = s
            .iter()
            .zip(other.iter())
            .flat_map(|((a, _), (b, _))| [a, b])
            .collect();
        let id = |name| BenchmarkId::new(name, n);

        let mut g = group(c, "clifford", s.len());
        bench_mut(&mut g, id("h"), &s, |s| s.h(CENTRE));
        bench_mut(&mut g, id("s"), &s, |s| s.s(CENTRE));
        bench_mut(&mut g, id("cnot"), &s, |s| s.cnot(CENTRE, CENTRE + 1));
        bench_mut(&mut g, id("h_many"), &s, |s| s.h_many(&layer));
        bench_mut(&mut g, id("z"), &s, |s| s.z(CENTRE));
        bench_mut(&mut g, id("sqrt_x"), &s, |s| s.sqrt_x(CENTRE));
        bench_mut(&mut g, id("cz"), &s, |s| s.cz(CENTRE, CENTRE + 1));
        g.finish();

        let mut g = group(c, "rotations", s.len());
        bench_mut(&mut g, id("rz"), &s, |s| s.rz(CENTRE, 0.3));
        bench_mut(&mut g, id("rzz"), &s, |s| s.rzz(CENTRE, CENTRE + 1, 0.3));
        bench_mut(&mut g, id("r"), &s, |s| s.r(CENTRE, 0.4, 0.3));
        g.finish();

        let mut g = group(c, "noise", s.len());
        bench_mut(&mut g, id("depolarize1"), &s, |s| {
            s.depolarize1(CENTRE, 0.01)
        });
        bench_mut(&mut g, id("depolarize2"), &s, |s| {
            s.depolarize2(CENTRE, CENTRE + 1, 0.01)
        });
        bench_mut(&mut g, id("amplitude_damping"), &s, |s| {
            s.amplitude_damping(CENTRE, 0.01)
        });
        g.finish();

        let mut g = group(c, "loss", lossy.len());
        bench_mut(&mut g, id("loss_channel"), &lossy, |s| {
            s.loss_channel(CENTRE, 0.01)
        });
        bench_mut(&mut g, id("correlated"), &lossy, |s| {
            s.correlated_loss_channel(CENTRE, CENTRE + 1, [0.01, 0.01, 0.001])
        });
        g.finish();

        let mut g = group(c, "truncation", s.len());
        bench_mut(&mut g, id("threshold"), &s, |s| s.truncate());
        bench_mut(&mut g, id("weight"), &weighted, |s| s.truncate());
        bench_mut(&mut g, id("preserved"), &preserved, |s| s.truncate());
        g.finish();

        let mut g = group(c, "algebra", s.len());
        g.bench_function(id("from_terms"), |b| {
            b.iter_batched(
                || terms.clone(),
                |t| black_box(Sum::from_terms_with_policy(N, THRESHOLD, t)),
                BatchSize::LargeInput,
            )
        });
        bench_mut(&mut g, id("add_assign"), &s, |s| *s += &other);
        bench_mut(&mut g, id("apply_rekey"), &s, |s| {
            s.apply(RekeyProducer::new(|k: &PauliWord, c: &f64| {
                (k.with_bits_toggled(CENTRE, true, false), *c)
            }))
        });
        g.finish();

        let mut g = group(c, "product", cs.len());
        bench_mut(&mut g, id("mul_word"), &cs, |s| s.mul_word_assign(&x));
        bench_mut(&mut g, id("mul_sum_x8"), &CSum::new(N), |acc| {
            cs.multiply_into(&small, acc)
        });
        bench_mut(&mut g, id("mul_sum_x8_in_place"), &cs, |s| {
            s.multiply_in_place(&small)
        });
        g.finish();

        let mut g = group(c, "readout", s.len());
        bench_ref(&mut g, id("trace_zero"), || s.trace(&zero));
        bench_ref(&mut g, id("trace_fixed"), || s.trace(&fixed));
        bench_ref(&mut g, id("trace_parsed"), || s.trace(&parsed));
        bench_ref(&mut g, id("get"), || {
            probes[..s.len()]
                .iter()
                .filter_map(|k| s.get(k))
                .sum::<f64>()
        });
        bench_ref(&mut g, id("overlap"), || s.overlap(&other));
        bench_mut(&mut g, id("project_z"), &s, |s| s.p0(CENTRE));
        g.finish();
    }
}

/// 1024 dense random words: every site a uniformly random Pauli.
fn random_words<A: PauliStorage>(n_sites: usize, seed: u64) -> Vec<PauliWord<A>> {
    let mut rng = Rng::new(seed);
    let mut word = || {
        (0..n_sites)
            .map(|_| ['I', 'X', 'Y', 'Z'][rng.below(4)])
            .collect::<String>()
    };
    (0..1024)
        .map(|_| PauliWord::from(word().as_str()))
        .collect()
}

fn bench_key_mul<A: PauliStorage>(g: &mut BenchmarkGroup<WallTime>, n_sites: usize) {
    let (lhs, rhs) = (random_words::<A>(n_sites, 6), random_words::<A>(n_sites, 7));
    bench_ref(g, BenchmarkId::new("key_mul", n_sites), || {
        lhs.iter().zip(&rhs).for_each(|(l, r)| {
            black_box(l.key_mul(r));
        })
    });
}

fn bench_fixed(c: &mut Criterion) {
    let (lhs, rhs) = (complex_state(256, 4), complex_state(256, 5));
    let mut g = group(c, "product", lhs.len() * rhs.len());
    let id = BenchmarkId::new("mul_sum_square", 256);
    bench_mut(&mut g, id, &CSum::new(N), |acc| {
        lhs.multiply_into(&rhs, acc)
    });
    g.finish();

    let mut g = group(c, "pauli-word", 1024);
    bench_key_mul::<u64>(&mut g, 64);
    bench_key_mul::<[u64; 16]>(&mut g, 1024);
    g.finish();

    let pattern = PauliPattern::parse("[XZ]{10}").unwrap();
    let mut g = group(c, "pattern", 1 << 10);
    g.bench_function("enumerate", |b| {
        b.iter(|| black_box(pattern.enumerate_matches::<u64>(N).count()))
    });
    g.finish();
}

criterion_group! {
    name = benches;
    config = configure();
    targets = bench_sized, bench_fixed
}
criterion_main!(benches);
