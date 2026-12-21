// SPDX-FileCopyrightText: 2026 The PPVM Authors
// SPDX-License-Identifier: Apache-2.0

use rand::RngExt;

use ppvm_traits_2::Measure;

use super::GeneralizedTableau;
use crate::VirtualState;

impl<V: VirtualState> GeneralizedTableau<V> {
    /// Unnormalized weights of the outcomes `0` and `1` of `Z_q`.
    pub(super) fn z_weights(&mut self, q: usize) -> [f64; 2] {
        let mut view = self.tableau.virtual_view();
        self.state.z_weights(&mut view, q)
    }

    /// Project onto outcome `m` of `Z_q`, which must have nonzero weight.
    pub(super) fn collapse(&mut self, q: usize, m: bool) {
        let mut view = self.tableau.virtual_view();
        self.state.collapse(&mut view, q, m);
    }

    /// Sample `Z_q` and collapse, whatever the status of `q`.
    pub(super) fn sample_z(&mut self, q: usize) -> bool {
        // Hot path: a stabilizer state measures on the tableau alone.
        if self.state.is_zero() {
            let rng = &mut self.rng;
            return self.tableau.measure(q, || rng.random());
        }
        let [w0, w1] = self.z_weights(q);
        let m = self.rng.random::<f64>() * (w0 + w1) < w1;
        self.collapse(q, m);
        m
    }

    /// [`measure`](Measure::measure) with readout error: the state collapses
    /// onto the true outcome, and the returned bit is flipped with
    /// probability `p`. A lost qubit gives `None` and draws nothing.
    pub fn measure_noisy(&mut self, q: usize, p: f64) -> Option<bool> {
        let m = self.measure(q)?;
        Some(self.flip_with_prob(m, p))
    }

    /// Flip `bit` with probability `p`, drawing from this simulator's RNG so
    /// one seed fixes every draw of a shot. `p = 0` draws nothing.
    pub fn flip_with_prob(&mut self, bit: bool, p: f64) -> bool {
        debug_assert!((0.0..=1.0).contains(&p), "p must be in [0, 1], got {p}");
        bit ^ (p > 0.0 && self.rng.random::<f64>() < p)
    }
}

/// Measure `Z_q` and collapse; `Some(true)` for `|1⟩`. A lost qubit gives
/// `None`, a leaked one its pinned bit.
impl<V: VirtualState> Measure for GeneralizedTableau<V> {
    fn measure(&mut self, q: usize) -> Option<bool> {
        if self.is_lost(q) {
            return None;
        }
        Some(self.sample_z(q))
    }

    /// With no active qubits, the live targets run as one batch on the
    /// tableau's `measure_many` and lost ones give `None`; otherwise one target
    /// at a time.
    fn measure_many(&mut self, targets: &[usize]) -> Vec<Option<bool>> {
        if !self.state.is_zero() {
            return targets.iter().map(|&q| self.measure(q)).collect();
        }
        let live: Vec<usize> = targets
            .iter()
            .copied()
            .filter(|&q| !self.is_lost(q))
            .collect();
        let mut outcomes = vec![false; live.len()];
        let rng = &mut self.rng;
        self.tableau
            .measure_many(&live, || rng.random(), &mut outcomes);
        let mut outcomes = outcomes.into_iter();
        targets
            .iter()
            .map(|&q| (!self.is_lost(q)).then(|| outcomes.next().unwrap()))
            .collect()
    }
}

#[cfg(test)]
mod tests {
    use ppvm_traits_2::{Clifford, LossChannel, Reset, TGate};

    use super::*;
    use crate::{ActiveDormant, DenseState};

    type Sim = GeneralizedTableau<ActiveDormant<DenseState>>;

    /// Bell pair: the two outcomes always agree, and both occur.
    #[test]
    fn bell_pair_outcomes_agree() {
        let mut ones = 0;
        for seed in 0..200 {
            let mut s = Sim::new_with_seed(2, seed);
            s.h(0);
            s.cnot(0, 1);
            let (a, b) = (s.measure(0).unwrap(), s.measure(1).unwrap());
            assert_eq!(a, b);
            ones += usize::from(a);
        }
        assert!((60..140).contains(&ones), "{ones} of 200");
    }

    /// `n` Bell pairs `(2i, 2i + 1)`, with `T` on each control when `t`.
    fn bell_pairs(n: usize, t: bool, seed: u64) -> Sim {
        let mut s = Sim::new_with_seed(2 * n, seed);
        for i in 0..n {
            s.h(2 * i);
            if t {
                s.t(2 * i);
            }
            s.cnot(2 * i, 2 * i + 1);
        }
        s
    }

    /// Batched Bell pairs, enough for the tableau's column-major path: each
    /// pair agrees, about half are `1`, and measuring again repeats.
    #[test]
    fn measure_many_on_bell_pairs() {
        let n = 100;
        let targets: Vec<usize> = (0..2 * n).collect();
        for seed in 0..5 {
            let mut s = bell_pairs(n, false, seed);
            let m: Vec<bool> = s.measure_many(&targets).into_iter().flatten().collect();
            assert_eq!(m.len(), 2 * n);
            assert!(m.chunks(2).all(|p| p[0] == p[1]));
            let ones = m.iter().step_by(2).filter(|&&b| b).count();
            assert!((25..75).contains(&ones), "{ones} of {n}");
            let again: Vec<bool> = s.measure_many(&targets).into_iter().flatten().collect();
            assert_eq!(again, m);
        }
    }

    /// The per-target fallback: active qubits (from `T`) and a lost qubit,
    /// which gives `None` while its partner is still measured.
    #[test]
    fn measure_many_with_active_or_lost_qubits() {
        let targets: Vec<usize> = (0..8).collect();
        for seed in 0..20 {
            let mut s = bell_pairs(4, true, seed);
            assert!(!s.state().is_zero());
            let m = s.measure_many(&targets);
            assert!(m.chunks(2).all(|p| p[0].is_some() && p[0] == p[1]));

            let mut s = bell_pairs(4, false, seed);
            s.loss_channel(0, 1.0);
            let m = s.measure_many(&targets);
            assert_eq!(m[0], None);
            assert!(m[1].is_some());
            assert!(m[2..].chunks(2).all(|p| p[0].is_some() && p[0] == p[1]));
        }
    }

    /// A measured qubit stays in its outcome, and reset leaves `|0⟩`.
    #[test]
    fn measurement_repeats_and_reset_clears() {
        for seed in 0..50 {
            let mut s = Sim::new_with_seed(3, seed);
            s.h(0);
            s.cnot(0, 1);
            s.sqrt_x(2);
            s.cz(1, 2);
            for q in 0..3 {
                let m = s.measure(q);
                assert_eq!(s.measure(q), m);
            }
            for q in 0..3 {
                s.reset(q);
                assert_eq!(s.measure(q), Some(false));
            }
        }
    }

    /// A fork carries the collapsed state: after measuring one half of a Bell
    /// pair, the fork's other half agrees with it.
    #[test]
    fn fork_keeps_the_collapsed_state() {
        for seed in 0..50 {
            let mut s = Sim::new_with_seed(2, seed);
            s.h(0);
            s.cnot(0, 1);
            let a = s.measure(0);
            let mut f = s.fork(Some(seed + 1000));
            assert_eq!(f.measure(1), a);
        }
    }

    /// Forks of a superposition sample independently: one seed repeats its
    /// outcome, different seeds give both outcomes.
    #[test]
    fn forks_sample_independently() {
        let mut s = Sim::new_with_seed(1, 0);
        s.h(0);
        let mut ones = 0;
        for seed in 0..200 {
            let m = s.fork(Some(seed)).measure(0);
            assert_eq!(s.fork(Some(seed)).measure(0), m);
            ones += usize::from(m.unwrap());
        }
        assert!((60..140).contains(&ones), "{ones} of 200");
    }

    /// `X` then measure is deterministic: `Z|1⟩ = −|1⟩`.
    #[test]
    fn x_flips_the_outcome() {
        let mut s = Sim::new_with_seed(1, 0);
        s.x(0);
        assert_eq!(s.measure(0), Some(true));
    }

    /// Readout error is classical: the flip rate is `p`, and the state keeps
    /// the true outcome, so a noiseless measurement afterwards reads it.
    #[test]
    fn readout_flips_at_rate_p_without_touching_the_state() {
        let (p, shots) = (0.15, 20_000);
        let mut flips = 0;
        for seed in 0..shots {
            let mut s = Sim::new_with_seed(2, seed);
            s.h(0);
            s.cnot(0, 1);
            let noisy = s.measure_noisy(0, p).unwrap();
            let truth = s.measure(1).unwrap();
            assert_eq!(s.measure(0), Some(truth), "state keeps the true outcome");
            flips += usize::from(noisy != truth);
        }
        let sigma = (p * (1.0 - p) / shots as f64).sqrt();
        let rate = flips as f64 / shots as f64;
        assert!((rate - p).abs() < 5.0 * sigma, "flip rate {rate}");
    }

    /// `p = 0` draws nothing, so a seed gives the same shot as plain
    /// `measure`; a lost qubit reads `None`.
    #[test]
    fn noiseless_readout_keeps_the_rng_stream() {
        let (mut a, mut b) = (Sim::new_with_seed(1, 3), Sim::new_with_seed(1, 3));
        for _ in 0..64 {
            a.h(0);
            b.h(0);
            assert_eq!(a.measure_noisy(0, 0.0), b.measure(0));
        }
        a.loss_channel(0, 1.0);
        assert_eq!(a.measure_noisy(0, 1.0), None);
    }
}
