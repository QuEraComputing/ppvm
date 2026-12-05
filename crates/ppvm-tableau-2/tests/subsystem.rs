// SPDX-FileCopyrightText: 2026 The PPVM Authors
// SPDX-License-Identifier: Apache-2.0

//! Subsystem statistics against brute force on the dense state vector.

use num_complex::Complex64 as C;
use ppvm_tableau_2::{ActiveDormant, DenseState, GeneralizedTableau};
use ppvm_traits_2::{Clifford, Pauli, RotationPauli};

type Sim = GeneralizedTableau<ActiveDormant<DenseState>>;

struct Rng(u64);

impl Rng {
    fn next(&mut self) -> usize {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        self.0 as usize
    }
    fn below(&mut self, n: usize) -> usize {
        self.next() % n
    }
}

/// A random state on `n` qubits with up to about `rotations` active qubits,
/// sometimes with projections and trimming.
fn random_state(n: usize, rng: &mut Rng, steps: usize, rotations: usize) -> Sim {
    let mut s = Sim::new_with_seed(n, rng.next() as u64);
    let axes = [Pauli::X, Pauli::Y, Pauli::Z];
    let mut done = 0;
    for _ in 0..steps {
        let q = rng.below(n);
        match rng.below(10) {
            0 | 1 => s.h(q),
            2 => s.s(q),
            3 | 4 if n > 1 => {
                let t = (q + 1 + rng.below(n - 1)) % n;
                s.cnot(q, t);
            }
            5 if n > 1 => {
                let t = (q + 1 + rng.below(n - 1)) % n;
                s.cz(q, t);
            }
            6 | 7 if done < rotations => {
                let w = 1 + rng.below(3.min(n));
                let mut qs: Vec<usize> = (0..n).collect();
                let p: Vec<(Pauli, usize)> = (0..w)
                    .map(|_| (axes[rng.below(3)], qs.remove(rng.below(qs.len()))))
                    .collect();
                s.rotate_pauli(&p, (rng.below(1000) as f64) * 0.00731 + 0.1);
                done += 1;
            }
            8 if rng.below(4) == 0 => {
                let p1 = s.z_probabilities(q)[1];
                if p1 > 1e-6 && p1 < 1.0 - 1e-6 {
                    s.project_z(q, rng.below(2) == 1);
                }
            }
            9 if rng.below(4) == 0 => {
                s.trim_active();
            }
            _ => s.x(q),
        }
    }
    s
}

/// Index of the full state for `y` on `qubits` and `x` on `others`.
fn index(qubits: &[usize], y: usize, others: &[usize], x: usize) -> usize {
    let mut i = 0;
    for (j, &q) in qubits.iter().enumerate() {
        i |= ((y >> j) & 1) << q;
    }
    for (j, &q) in others.iter().enumerate() {
        i |= ((x >> j) & 1) << q;
    }
    i
}

fn random_subset(n: usize, rng: &mut Rng) -> (Vec<usize>, Vec<usize>) {
    let m = 1 + rng.below(n.min(6));
    let mut all: Vec<usize> = (0..n).collect();
    let qubits: Vec<usize> = (0..m).map(|_| all.remove(rng.below(all.len()))).collect();
    (qubits, all)
}

#[test]
fn z_distribution_matches_brute_force() {
    let mut rng = Rng(0x1234_5678_9abc_def1);
    let mut active = 0;
    for round in 0..600 {
        let n = 2 + round % 9;
        let s = random_state(n, &mut rng, 40, (round / 9) % 7);
        active += usize::from(!s.state().active().is_empty());
        let v = s.state_vector();
        let (qubits, others) = random_subset(n, &mut rng);
        let got = s.z_distribution(&qubits);
        for y in 0..1usize << qubits.len() {
            let want: f64 = (0..1usize << others.len())
                .map(|x| v[index(&qubits, y, &others, x)].norm_sqr())
                .sum();
            assert!(
                (got[y] - want).abs() < 1e-9,
                "round {round}: p({y}) = {}, want {want} (qubits {qubits:?})",
                got[y]
            );
        }
    }
    assert!(active > 300, "only {active} states had active qubits");
}

#[test]
fn reduced_density_matrix_matches_brute_force() {
    let mut rng = Rng(0x0fed_cba9_8765_4321);
    let mut active = 0;
    for round in 0..600 {
        let n = 2 + round % 9;
        let s = random_state(n, &mut rng, 40, (round / 9) % 7);
        active += usize::from(!s.state().active().is_empty());
        let v = s.state_vector();
        let (qubits, others) = random_subset(n, &mut rng);
        let d = 1usize << qubits.len();
        let got = s.reduced_density_matrix(&qubits);
        for row in 0..d {
            for col in 0..d {
                let want: C = (0..1usize << others.len())
                    .map(|x| {
                        v[index(&qubits, row, &others, x)]
                            * v[index(&qubits, col, &others, x)].conj()
                    })
                    .sum();
                assert!(
                    (got[row * d + col] - want).norm() < 1e-9,
                    "round {round}: ρ[{row}][{col}] = {}, want {want} (qubits {qubits:?})",
                    got[row * d + col]
                );
            }
        }
    }
    assert!(active > 300, "only {active} states had active qubits");
}

#[test]
fn largest_conditional_ket_matches_brute_force() {
    let mut rng = Rng(0x5555_aaaa_3333_cccc);
    let mut active = 0;
    for round in 0..600 {
        let n = 2 + round % 9;
        let s = random_state(n, &mut rng, 40, (round / 9) % 7);
        active += usize::from(!s.state().active().is_empty());
        let v = s.state_vector();
        let (qubits, others) = random_subset(n, &mut rng);
        // Priority: the other qubits in a random order.
        let mut priority = others.clone();
        for i in (1..priority.len()).rev() {
            priority.swap(i, rng.below(i + 1));
        }
        let got = s
            .largest_conditional_ket(&qubits, &priority, 1e12)
            .expect("within budget");
        let d = 1usize << qubits.len();
        let ket_of =
            |x: usize| -> Vec<C> { (0..d).map(|y| v[index(&qubits, y, &others, x)]).collect() };
        let weight = |k: &[C]| -> f64 { k.iter().map(|a| a.norm_sqr()).sum() };
        let best = (0..1usize << others.len())
            .map(|x| weight(&ket_of(x)))
            .fold(0.0, f64::max);
        // Ties go to the smallest x in priority order.
        let key = |x: usize| -> Vec<usize> {
            priority
                .iter()
                .map(|q| (x >> others.iter().position(|o| o == q).unwrap()) & 1)
                .collect()
        };
        let x_best = (0..1usize << others.len())
            .filter(|&x| weight(&ket_of(x)) >= best * (1.0 - 1e-9))
            .min_by_key(|&x| key(x))
            .unwrap();
        let want = ket_of(x_best);
        // Same ket up to a global phase.
        let overlap: C = got.ket.iter().zip(&want).map(|(a, b)| a.conj() * b).sum();
        let err = weight(&got.ket) + weight(&want) - 2.0 * overlap.norm();
        assert!(
            err.abs() < 1e-9,
            "round {round}: ket off by {err} (qubits {qubits:?}, n {n}): got {:?}, want {want:?}",
            got.ket
        );
        let quality: f64 = (0..1usize << others.len())
            .map(|x| {
                let o: C = want.iter().zip(ket_of(x)).map(|(a, b)| a.conj() * b).sum();
                o.norm_sqr()
            })
            .sum();
        assert!(
            (got.quality - quality).abs() < 1e-9,
            "round {round}: quality {} want {quality}",
            got.quality
        );
    }
    assert!(active > 300, "only {active} states had active qubits");
}

/// Timing on a wide state (run with `--release -- --ignored --nocapture`).
#[test]
#[ignore]
fn wide_state_timings() {
    let mut rng = Rng(7);
    let n = 257;
    for k in [8usize, 12, 16, 18] {
        let mut s = Sim::new_with_seed(n, 1);
        // Spread entanglement over many qubits, then k rotations.
        for q in 0..n {
            s.h(q);
        }
        for _ in 0..600 {
            let a = rng.below(n);
            let b = (a + 1 + rng.below(n - 1)) % n;
            s.cnot(a, b);
        }
        for j in 0..k {
            s.rotate_pauli(
                &[(Pauli::Y, j * 3), (Pauli::Z, j * 3 + 1)],
                0.3 + 0.1 * j as f64,
            );
        }
        let qubits: Vec<usize> = (40..56).collect();
        let others: Vec<usize> = (0..n).filter(|q| !qubits.contains(q)).collect();
        let t = std::time::Instant::now();
        let p = s.z_distribution(&qubits);
        let t1 = t.elapsed();
        let t = std::time::Instant::now();
        let rho = s.reduced_density_matrix(&qubits[..8]);
        let t2 = t.elapsed();
        let t = std::time::Instant::now();
        let ket = s.largest_conditional_ket(&qubits, &others, 1e12);
        let t3 = t.elapsed();
        println!(
            "k={} active={}: distribution(16) {t1:?} (sum {:.6}), density(8) {t2:?} (trace {:.6}), ket(16) {t3:?} ({})",
            k,
            s.state().active().len(),
            p.iter().sum::<f64>(),
            (0..256).map(|i| rho[i * 256 + i].re).sum::<f64>(),
            ket.map_or("none".into(), |c| format!("quality {:.4}", c.quality)),
        );
    }
}
