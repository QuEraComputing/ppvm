// SPDX-FileCopyrightText: 2026 The PPVM Authors
// SPDX-License-Identifier: Apache-2.0

//! The query API against a plain state vector: Pauli-product rotations,
//! Clifford-angle rotations, expectation values, probabilities, postselection
//! and the dense state vector. No code is shared with the simulator.

use num_complex::Complex64 as C;
use ppvm_tableau_2::{ActiveDormant, DenseState, GeneralizedTableau};
use ppvm_traits_2::{
    Clifford, Measure, Pauli, RotationOne, RotationPauli, RotationTwo, TGate, U3Gate,
};

type Sim = GeneralizedTableau<ActiveDormant<DenseState>>;

const AXES: [Pauli; 3] = [Pauli::X, Pauli::Y, Pauli::Z];

fn c(re: f64, im: f64) -> C {
    C::new(re, im)
}

/// A state vector over `n` qubits; bit `q` of an index is qubit `q`.
#[derive(Clone)]
struct Reference {
    v: Vec<C>,
}

impl Reference {
    fn new(n: usize) -> Self {
        let mut v = vec![c(0.0, 0.0); 1 << n];
        v[0] = c(1.0, 0.0);
        Self { v }
    }

    fn one(&mut self, q: usize, u: [[C; 2]; 2]) {
        let bit = 1 << q;
        for i in (0..self.v.len()).filter(|i| i & bit == 0) {
            let (a, b) = (self.v[i], self.v[i | bit]);
            self.v[i] = u[0][0] * a + u[0][1] * b;
            self.v[i | bit] = u[1][0] * a + u[1][1] * b;
        }
    }

    fn cx(&mut self, ctl: usize, tgt: usize) {
        let (cb, tb) = (1 << ctl, 1 << tgt);
        for i in (0..self.v.len()).filter(|i| i & cb != 0 && i & tb == 0) {
            self.v.swap(i, i | tb);
        }
    }

    fn cz(&mut self, a: usize, b: usize) {
        let m = (1 << a) | (1 << b);
        for (i, x) in self.v.iter_mut().enumerate() {
            if i & m == m {
                *x = -*x;
            }
        }
    }

    /// `P v` for `P = ⊗ P_q`.
    fn pauli(&self, factors: &[(Pauli, usize)]) -> Vec<C> {
        let mut out = vec![c(0.0, 0.0); self.v.len()];
        for (i, &a) in self.v.iter().enumerate() {
            let (mut j, mut f) = (i, c(1.0, 0.0));
            for &(p, q) in factors {
                let bit = (i >> q) & 1 == 1;
                match p {
                    Pauli::I => {}
                    Pauli::X => j ^= 1 << q,
                    Pauli::Y => {
                        j ^= 1 << q;
                        f *= if bit { c(0.0, -1.0) } else { c(0.0, 1.0) };
                    }
                    Pauli::Z => {
                        if bit {
                            f = -f;
                        }
                    }
                }
            }
            out[j] += f * a;
        }
        out
    }

    /// `exp(−i θ/2 P)`.
    fn rotate(&mut self, factors: &[(Pauli, usize)], theta: f64) {
        let pv = self.pauli(factors);
        let (s, co) = (theta / 2.0).sin_cos();
        for (x, p) in self.v.iter_mut().zip(pv) {
            *x = co * *x + c(0.0, -s) * p;
        }
    }

    fn expectation(&self, factors: &[(Pauli, usize)]) -> f64 {
        let pv = self.pauli(factors);
        self.v
            .iter()
            .zip(&pv)
            .map(|(a, b)| a.conj() * b)
            .sum::<C>()
            .re
    }

    fn probability(&self, q: usize, outcome: bool) -> f64 {
        self.v
            .iter()
            .enumerate()
            .filter(|(i, _)| ((i >> q) & 1 == 1) == outcome)
            .map(|(_, a)| a.norm_sqr())
            .sum()
    }

    fn project(&mut self, q: usize, outcome: bool) {
        for (i, a) in self.v.iter_mut().enumerate() {
            if ((i >> q) & 1 == 1) != outcome {
                *a = c(0.0, 0.0);
            }
        }
        let norm = self.v.iter().map(|a| a.norm_sqr()).sum::<f64>().sqrt();
        self.v.iter_mut().for_each(|a| *a /= norm);
    }
}

fn gate_matrix(g: usize) -> [[C; 2]; 2] {
    let (o, l, i) = (c(0.0, 0.0), c(1.0, 0.0), c(0.0, 1.0));
    let r = std::f64::consts::FRAC_1_SQRT_2;
    let (p, m) = (c(0.5, 0.5), c(0.5, -0.5));
    match g {
        0 => [[c(r, 0.0), c(r, 0.0)], [c(r, 0.0), c(-r, 0.0)]], // H
        1 => [[l, o], [o, i]],                                  // S
        2 => [[l, o], [o, -i]],                                 // S†
        3 => [[p, m], [m, p]],                                  // √X
        4 => [[o, l], [l, o]],                                  // X
        _ => [[l, o], [o, C::from_polar(1.0, std::f64::consts::FRAC_PI_4)]], // T
    }
}

struct Rng(u64);

impl Rng {
    fn next(&mut self) -> usize {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        self.0 as usize
    }

    fn angle(&mut self) -> f64 {
        (self.next() % 10_000) as f64 * 0.000_628_3 - 3.0
    }

    /// A random non-identity Pauli product on distinct qubits.
    fn product(&mut self, n: usize, max_weight: usize) -> Vec<(Pauli, usize)> {
        let weight = 1 + self.next() % max_weight.min(n);
        let mut qubits: Vec<usize> = (0..n).collect();
        (0..weight)
            .map(|_| {
                let q = qubits.remove(self.next() % qubits.len());
                (AXES[self.next() % 3], q)
            })
            .collect()
    }
}

/// One random step on both: a Clifford, T, or a rotation (Pauli product, one-
/// or two-qubit, U3), with an angle that is a Clifford angle a third of the time.
fn random_step(s: &mut Sim, r: &mut Reference, rng: &mut Rng, n: usize, cliffords_only: bool) {
    let q = rng.next() % n;
    let kind = rng.next() % if cliffords_only { 3 } else { 7 };
    let theta = if rng.next().is_multiple_of(3) {
        // A Clifford angle, sometimes with rounding.
        (rng.next() % 9) as f64 * std::f64::consts::FRAC_PI_2 - 2.0 * std::f64::consts::PI
            + if rng.next().is_multiple_of(2) {
                1e-14
            } else {
                0.0
            }
    } else {
        rng.angle()
    };
    match kind {
        0 => {
            let g = rng.next() % 5;
            match g {
                0 => s.h(q),
                1 => s.s(q),
                2 => s.s_dag(q),
                3 => s.sqrt_x(q),
                _ => s.x(q),
            }
            r.one(q, gate_matrix(g));
        }
        1 if n > 1 => {
            let t = (q + 1 + rng.next() % (n - 1)) % n;
            if rng.next().is_multiple_of(2) {
                s.cnot(q, t);
                r.cx(q, t);
            } else {
                s.cz(q, t);
                r.cz(q, t);
            }
        }
        1 | 2 => {
            // A Clifford-angle Pauli-product rotation.
            let p = rng.product(n, 4);
            let k = (rng.next() % 8) as f64;
            s.rotate_pauli(&p, k * std::f64::consts::FRAC_PI_2);
            r.rotate(&p, k * std::f64::consts::FRAC_PI_2);
        }
        3 => {
            s.t(q);
            r.one(q, gate_matrix(5));
        }
        4 => {
            let p = rng.product(n, 4);
            s.rotate_pauli(&p, theta);
            r.rotate(&p, theta);
        }
        5 => {
            let axis = AXES[rng.next() % 3];
            if n > 1 && rng.next().is_multiple_of(2) {
                let b = (q + 1 + rng.next() % (n - 1)) % n;
                let axis_b = AXES[rng.next() % 3];
                s.rotate_2(axis, axis_b, q, b, theta);
                r.rotate(&[(axis, q), (axis_b, b)], theta);
            } else {
                s.rotate_1(axis, q, theta);
                r.rotate(&[(axis, q)], theta);
            }
        }
        _ => {
            let (phi, lambda) = (rng.angle(), rng.angle());
            s.u3(q, theta, phi, lambda);
            // U3 = RZ(φ)·RY(θ)·RZ(λ), RZ(λ) first.
            r.rotate(&[(Pauli::Z, q)], lambda);
            r.rotate(&[(Pauli::Y, q)], theta);
            r.rotate(&[(Pauli::Z, q)], phi);
        }
    }
}

/// Max distance between `a` and `b` after removing the global phase.
fn distance_up_to_phase(a: &[C], b: &[C]) -> f64 {
    let (k, _) = b
        .iter()
        .enumerate()
        .max_by(|x, y| x.1.norm_sqr().total_cmp(&y.1.norm_sqr()))
        .unwrap();
    let phase = b[k] * a[k].conj() / (b[k] * a[k].conj()).norm();
    a.iter()
        .zip(b)
        .map(|(x, y)| (x * phase - y).norm())
        .fold(0.0, f64::max)
}

/// Every Pauli string on `n` qubits, as factor lists.
fn all_paulis(n: usize) -> Vec<Vec<(Pauli, usize)>> {
    let axes = [Pauli::I, Pauli::X, Pauli::Y, Pauli::Z];
    (0..4usize.pow(n as u32))
        .map(|code| (0..n).map(|q| (axes[(code >> (2 * q)) & 3], q)).collect())
        .collect()
}

#[test]
fn state_vector_and_expectations_match_reference() {
    let mut rng = Rng(0x9e37_79b9_7f4a_7c15);
    for n in 1..=4 {
        let paulis = all_paulis(n);
        for round in 0..25 {
            let mut s = Sim::new_with_seed(n, round);
            let mut r = Reference::new(n);
            for step in 0..40 {
                random_step(&mut s, &mut r, &mut rng, n, false);
                let d = distance_up_to_phase(&s.state_vector(), &r.v);
                assert!(
                    d < 1e-9,
                    "n = {n} round {round} step {step}: state vector off by {d}"
                );
                for p in &paulis {
                    let (got, want) = (s.expectation(p), r.expectation(p));
                    assert!(
                        (got - want).abs() < 1e-9,
                        "n = {n} round {round} step {step}: ⟨{p:?}⟩ = {got}, want {want}"
                    );
                }
            }
        }
    }
}

#[test]
fn state_vector_of_wide_clifford_circuits() {
    let mut rng = Rng(0x2545_f491_4f6c_dd1d);
    for n in [5, 8, 11] {
        for round in 0..5 {
            let mut s = Sim::new_with_seed(n, round);
            let mut r = Reference::new(n);
            for _ in 0..200 {
                random_step(&mut s, &mut r, &mut rng, n, true);
            }
            assert!(
                s.state().active().is_empty(),
                "Clifford circuits stay stabilizer"
            );
            let d = distance_up_to_phase(&s.state_vector(), &r.v);
            assert!(d < 1e-9, "n = {n} round {round}: state vector off by {d}");
        }
    }
}

#[test]
fn clifford_angles_do_not_activate_qubits() {
    let n = 3;
    let mut s = Sim::new_with_seed(n, 1);
    s.h(0);
    s.cnot(0, 1);
    let quarter = std::f64::consts::FRAC_PI_2;
    for k in -8..=8 {
        let theta = k as f64 * quarter * (1.0 + 1e-15);
        s.rotate_1(Pauli::X, 0, theta);
        s.rotate_2(Pauli::Y, Pauli::Z, 1, 2, theta);
        s.rotate_pauli(&[(Pauli::X, 0), (Pauli::Y, 1), (Pauli::Z, 2)], theta);
        s.u3(2, theta, quarter, -theta);
    }
    s.rotate_1(Pauli::Z, 1, 0.0);
    assert!(s.state().active().is_empty());
    // A non-Clifford angle does activate.
    s.rotate_1(Pauli::X, 2, 0.1);
    assert_eq!(s.state().active().len(), 1);
}

#[test]
fn projection_matches_reference() {
    let mut rng = Rng(0x6a09_e667_f3bc_c908);
    let n = 4;
    let paulis = all_paulis(n);
    for round in 0..40 {
        let mut s = Sim::new_with_seed(n, round);
        let mut r = Reference::new(n);
        for _ in 0..25 {
            random_step(&mut s, &mut r, &mut rng, n, round % 4 == 0);
        }
        for _ in 0..3 {
            let (q, outcome) = (rng.next() % n, rng.next() % 2 == 1);
            let [p0, p1] = s.z_probabilities(q);
            assert!((p1 - r.probability(q, true)).abs() < 1e-9);
            assert!((p0 + p1 - 1.0).abs() < 1e-12);
            let want = r.probability(q, outcome);
            let before = s.state_vector();
            let got = s.project_z(q, outcome);
            if want < 1e-12 {
                assert_eq!(got, 0.0, "round {round}: impossible outcome");
                assert!(distance_up_to_phase(&s.state_vector(), &before) < 1e-12);
                continue;
            }
            assert!(
                (got - want).abs() < 1e-9,
                "round {round}: P = {got}, want {want}"
            );
            r.project(q, outcome);
            assert!(distance_up_to_phase(&s.state_vector(), &r.v) < 1e-9);
            for p in &paulis {
                assert!((s.expectation(p) - r.expectation(p)).abs() < 1e-9);
            }
        }
    }
}

#[test]
fn projection_trait_and_measurement_agree() {
    use ppvm_traits_2::Projection;
    let mut s = Sim::new_with_seed(2, 3);
    s.h(0);
    s.t(0);
    s.cnot(0, 1);
    s.p1(0);
    assert_eq!(s.measure(1), Some(true));
    assert!((s.expectation(&[(Pauli::Z, 0)]) + 1.0).abs() < 1e-12);
}

#[test]
#[should_panic(expected = "impossible outcome")]
fn projection_trait_panics_on_impossible_outcome() {
    use ppvm_traits_2::Projection;
    let mut s = Sim::new_with_seed(1, 0);
    s.p1(0);
}

#[test]
fn active_qubit_limit_skips_and_reports() {
    let mut s = Sim::new_with_seed(3, 0);
    s.set_max_active_qubits(Some(1));
    for q in 0..3 {
        s.h(q);
    }
    s.t(0);
    assert!(!s.active_limit_exceeded());
    s.t(1);
    assert!(s.active_limit_exceeded());
    assert_eq!(s.state().active().len(), 1);
    // Rotations within the active span still apply.
    s.t(0);
    assert_eq!(s.state().active().len(), 1);
}

/// CCX from Cliffords and T gates (Nielsen & Chuang 4.9).
fn toffoli(s: &mut Sim, r: &mut Reference, a: usize, b: usize, t: usize) {
    let tg = |s: &mut Sim, r: &mut Reference, q: usize, dag: bool| {
        if dag {
            s.t_dag(q);
            r.one(
                q,
                [
                    [c(1.0, 0.0), c(0.0, 0.0)],
                    [
                        c(0.0, 0.0),
                        C::from_polar(1.0, -std::f64::consts::FRAC_PI_4),
                    ],
                ],
            );
        } else {
            s.t(q);
            r.one(q, gate_matrix(5));
        }
    };
    let cx = |s: &mut Sim, r: &mut Reference, x: usize, y: usize| {
        s.cnot(x, y);
        r.cx(x, y);
    };
    s.h(t);
    r.one(t, gate_matrix(0));
    cx(s, r, b, t);
    tg(s, r, t, true);
    cx(s, r, a, t);
    tg(s, r, t, false);
    cx(s, r, b, t);
    tg(s, r, t, true);
    cx(s, r, a, t);
    tg(s, r, b, false);
    tg(s, r, t, false);
    s.h(t);
    r.one(t, gate_matrix(0));
    cx(s, r, a, b);
    tg(s, r, a, false);
    tg(s, r, b, true);
    cx(s, r, a, b);
}

#[test]
fn trim_retires_restored_qubits() {
    // Toffolis on basis states activate qubits, but leave basis states.
    let n = 4;
    let mut s = Sim::new_with_seed(n, 0);
    let mut r = Reference::new(n);
    for q in [0, 1, 3] {
        s.x(q);
        r.one(q, gate_matrix(4));
    }
    toffoli(&mut s, &mut r, 0, 1, 2);
    toffoli(&mut s, &mut r, 2, 3, 0);
    assert!(!s.state().active().is_empty());
    let before = s.state_vector();
    let retired = s.trim_active();
    assert!(retired > 0);
    assert!(
        s.state().active().is_empty(),
        "every qubit is a basis state"
    );
    assert!(distance_up_to_phase(&s.state_vector(), &before) < 1e-12);
    assert!(distance_up_to_phase(&s.state_vector(), &r.v) < 1e-9);

    // T then T† on |+⟩ leaves an X eigenstate.
    let mut s = Sim::new_with_seed(2, 0);
    s.h(0);
    s.h(1);
    s.cnot(1, 0);
    s.t(0);
    s.t_dag(0);
    assert_eq!(s.trim_active(), 1);
    assert!(s.state().active().is_empty());
    assert!((s.expectation(&[(Pauli::X, 0), (Pauli::X, 1)]) - 1.0).abs() < 1e-12);

    // A magic state is not an eigenstate of X, Y or Z: it stays active.
    let mut s = Sim::new_with_seed(1, 0);
    s.h(0);
    s.t(0);
    assert_eq!(s.trim_active(), 0);
    assert_eq!(s.state().active().len(), 1);
}

#[test]
fn trim_never_changes_the_state() {
    let mut rng = Rng(0x3c6e_f372_fe94_f82b);
    let n = 4;
    let paulis = all_paulis(n);
    for round in 0..30 {
        let mut s = Sim::new_with_seed(n, round);
        let mut r = Reference::new(n);
        for _ in 0..40 {
            random_step(&mut s, &mut r, &mut rng, n, false);
            if rng.next().is_multiple_of(3) {
                s.trim_active();
            }
        }
        s.trim_active();
        assert!(
            distance_up_to_phase(&s.state_vector(), &r.v) < 1e-9,
            "round {round}"
        );
        for p in &paulis {
            assert!((s.expectation(p) - r.expectation(p)).abs() < 1e-9);
        }
    }
}
