// SPDX-FileCopyrightText: 2026 The PPVM Authors
// SPDX-License-Identifier: Apache-2.0

use rand::SeedableRng;
use rand::rngs::SmallRng;

use num_complex::Complex64;
use ppvm_traits_2::{Clifford, Pauli};

use super::status::QubitStatus;
use crate::{InverseTableau, VirtualState};

/// The state `|ψ⟩ = C |χ⟩`: the Clifford `C` as an [`InverseTableau`], and the
/// virtual state `|χ⟩` in the representation `V`.
///
/// Physical gates `C ← G·C` touch only the tableau. Measurements ask `V` for
/// the outcome weights, sample here, and let `V` collapse. Lost and leaked
/// qubits are tracked here; the tableau and `V` never see them.
#[derive(Clone, Debug)]
pub struct GeneralizedTableau<V: VirtualState> {
    pub(super) tableau: InverseTableau,
    pub(super) state: V,
    pub(super) status: Vec<QubitStatus>,
    pub(super) rng: SmallRng,
}

impl<V: VirtualState> GeneralizedTableau<V> {
    /// `|0…0⟩` on `n` qubits, with the RNG seeded from OS entropy.
    pub fn new(n: usize) -> Self {
        Self::with_rng(n, rand::make_rng())
    }

    /// Same as [`new`](Self::new), but seed the RNG deterministically.
    pub fn new_with_seed(n: usize, seed: u64) -> Self {
        Self::with_rng(n, SmallRng::seed_from_u64(seed))
    }

    /// Clone the state but reseed the RNG, giving an independent simulation
    /// branch. `Some(seed)` seeds it deterministically; `None` from OS entropy.
    pub fn fork(&self, seed: Option<u64>) -> Self {
        let mut forked = self.clone();
        forked.rng = match seed {
            Some(s) => SmallRng::seed_from_u64(s),
            None => rand::make_rng(),
        };
        forked
    }

    /// Back to `|0…0⟩` with every qubit live, as from [`new`](Self::new). The
    /// RNG is not reseeded, so later draws continue its stream.
    pub fn reset_all(&mut self) {
        let n = self.num_qubits();
        self.tableau = InverseTableau::new(n);
        self.state = V::new(n);
        self.status.fill(QubitStatus::Live);
    }

    fn with_rng(n: usize, rng: SmallRng) -> Self {
        Self {
            tableau: InverseTableau::new(n),
            state: V::new(n),
            status: vec![QubitStatus::Live; n],
            rng,
        }
    }

    pub fn num_qubits(&self) -> usize {
        self.tableau.num_qubits()
    }

    pub fn tableau(&self) -> &InverseTableau {
        &self.tableau
    }

    pub fn state(&self) -> &V {
        &self.state
    }

    /// The status of `q`: live, lost or leaked.
    pub fn status(&self, q: usize) -> QubitStatus {
        self.status[q]
    }

    /// Whether `q` is lost: gates skip it and measuring it gives `None`.
    pub fn is_lost(&self, q: usize) -> bool {
        self.status[q] == QubitStatus::Lost
    }

    /// Whether `q` is leaked: gates skip it and measuring it gives the pinned bit.
    pub fn is_leaked(&self, q: usize) -> bool {
        self.status[q] == QubitStatus::Leaked
    }

    /// Whether `q` is lost or leaked, so gates skip it.
    pub(super) fn is_inactive(&self, q: usize) -> bool {
        self.status[q].is_inactive()
    }

    /// `|ψ⟩ ← (a·I + b·∏ Z_q) |ψ⟩` over `qubits`, which must be distinct.
    /// Inactive qubits are dropped, as gates skip them.
    pub(super) fn rotate_z(&mut self, qubits: &[usize], a: Complex64, b: Complex64) {
        let live: Vec<usize>;
        let qubits = if qubits.iter().any(|&q| self.is_inactive(q)) {
            live = qubits
                .iter()
                .copied()
                .filter(|&q| !self.is_inactive(q))
                .collect();
            if live.is_empty() {
                return;
            }
            &live[..]
        } else {
            qubits
        };
        let mut view = self.tableau.virtual_view();
        self.state.rotate(&mut view, qubits, a, b);
    }

    /// `exp(−i θ/2 ∏ Z_q) = cos(θ/2)·I − i sin(θ/2)·∏ Z_q`.
    pub(super) fn rz_product(&mut self, qubits: &[usize], theta: f64) {
        let (s, c) = (theta / 2.0).sin_cos();
        self.rotate_z(qubits, Complex64::new(c, 0.0), Complex64::new(0.0, -s));
    }

    /// Map `axis` on `q` to `Z`: apply `W` with `W·axis·W† = Z`.
    pub(super) fn axis_to_z(&mut self, axis: Pauli, q: usize) {
        match axis {
            Pauli::X => self.h(q),
            Pauli::Y => {
                self.s_dag(q);
                self.h(q);
            }
            Pauli::Z | Pauli::I => {}
        }
    }

    /// Undo [`axis_to_z`](Self::axis_to_z): apply `W†`.
    pub(super) fn z_to_axis(&mut self, axis: Pauli, q: usize) {
        match axis {
            Pauli::X => self.h(q),
            Pauli::Y => {
                self.h(q);
                self.s(q);
            }
            Pauli::Z | Pauli::I => {}
        }
    }
}

#[cfg(test)]
mod tests {
    use ppvm_traits_2::{LeakageChannel, LossChannel, Measure, RotationOne, TGate};

    use super::*;
    use crate::{ActiveDormant, DenseState};

    type Sim = GeneralizedTableau<ActiveDormant<DenseState>>;

    /// After non-Clifford gates, a measurement, loss and leakage, `reset_all`
    /// gives the same state as a fresh simulator, but keeps the RNG stream.
    #[test]
    fn reset_all_matches_a_fresh_state_and_keeps_the_rng() {
        let fresh = Sim::new_with_seed(4, 7);
        let mut s = fresh.clone();
        s.h(0);
        s.t(0);
        s.cx(0, 1);
        s.rx(2, 0.7);
        s.measure(2);
        s.loss_channel(0, 1.0);
        s.leakage_channel(1, 0.0, 1.0);
        s.rx(3, 0.3);
        assert!(!s.state().is_zero());
        s.reset_all();
        assert_eq!(s.tableau(), fresh.tableau());
        assert_eq!(s.state(), fresh.state());
        assert!((0..4).all(|q| !s.is_lost(q) && !s.is_leaked(q)));

        // Same state, so only the RNG can tell the two apart.
        let mut f = fresh.clone();
        let draws = |sim: &mut Sim| -> Vec<bool> {
            (0..64)
                .map(|_| {
                    sim.h(0);
                    sim.measure(0).unwrap()
                })
                .collect()
        };
        assert_ne!(draws(&mut s), draws(&mut f), "reset_all reseeded the RNG");
    }
}
