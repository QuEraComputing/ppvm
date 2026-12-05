// SPDX-FileCopyrightText: 2026 The PPVM Authors
// SPDX-License-Identifier: Apache-2.0

//! Exact queries and projections: expectation values, outcome probabilities,
//! postselection, and the dense state vector.

use num_complex::Complex64;
use ppvm_traits_2::{Pauli, Projection};

use super::GeneralizedTableau;
use crate::{ActiveDormant, DenseState, VirtualState};

/// Probabilities at or below this are treated as zero by
/// [`GeneralizedTableau::project_z`]: an impossible branch's weight is a
/// rounding residue of order ε².
pub const IMPOSSIBLE_PROBABILITY: f64 = 1e-24;

impl<V: VirtualState> GeneralizedTableau<V> {
    /// `⟨ψ| P |ψ⟩` for the Pauli string `P = ⊗ P_q` over `factors`, whose qubits
    /// must be distinct. Exact, and leaves the state unchanged. Ignores loss
    /// and leakage: it is the expectation in the computational state.
    pub fn expectation(&self, factors: &[(Pauli, usize)]) -> f64 {
        let o = self.tableau.conjugate(factors);
        self.state.expectation(o.row())
    }

    /// The probabilities of the outcomes `0` and `1` of `Z_q`, without changing
    /// the state. `q` must be live (neither lost nor leaked).
    pub fn z_probabilities(&mut self, q: usize) -> [f64; 2] {
        assert!(!self.is_inactive(q), "qubit {q} is lost or leaked");
        let [w0, w1] = self.z_weights(q);
        let total = w0 + w1;
        [w0 / total, w1 / total]
    }

    /// Postselect `Z_q` onto `outcome`: project, renormalize, and return the
    /// probability the outcome had. An impossible outcome (probability at most
    /// [`IMPOSSIBLE_PROBABILITY`]) returns `0` and leaves the state unchanged,
    /// since the projected state is zero. `q` must be live.
    pub fn project_z(&mut self, q: usize, outcome: bool) -> f64 {
        let p = self.z_probabilities(q)[usize::from(outcome)];
        if p <= IMPOSSIBLE_PROBABILITY {
            return 0.0;
        }
        self.track_projection(q, outcome, p);
        self.collapse(q, outcome);
        p
    }

    /// Retire active virtual qubits that have become unentangled eigenstates of
    /// X, Y or Z (e.g. ancillas restored to `|0⟩` or `|+⟩` after a non-Clifford
    /// sequence), so later operations stop paying for them. `|ψ⟩` is unchanged.
    /// Returns how many were retired. Costs `O(k 2^k)` for `k` active qubits.
    pub fn trim_active(&mut self) -> usize {
        let mut view = self.tableau.virtual_view();
        self.state.trim(&mut view)
    }

    /// Cap the number of active virtual qubits, i.e. the memory of the virtual
    /// state (`2^k` amplitudes for `k` active qubits). A rotation that needs
    /// more is skipped and [`active_limit_exceeded`](Self::active_limit_exceeded)
    /// becomes `true`; the state then no longer follows the circuit. `None`
    /// (the default) means no cap beyond the representation's own.
    pub fn set_max_active_qubits(&mut self, limit: Option<usize>) {
        self.state.set_max_active(limit);
    }

    /// Whether a rotation was skipped because of
    /// [`set_max_active_qubits`](Self::set_max_active_qubits). Sticky.
    pub fn active_limit_exceeded(&self) -> bool {
        self.state.limit_exceeded()
    }
}

/// `|0⟩⟨0|` and `|1⟩⟨1|` on `Z_q`, renormalized. Panics on an impossible
/// outcome; see [`GeneralizedTableau::project_z`] for the probability.
impl<V: VirtualState> Projection for GeneralizedTableau<V> {
    fn p0(&mut self, qubit: usize) {
        assert!(
            self.project_z(qubit, false) > 0.0,
            "projecting qubit {qubit} onto an impossible outcome"
        );
    }

    fn p1(&mut self, qubit: usize) {
        assert!(
            self.project_z(qubit, true) > 0.0,
            "projecting qubit {qubit} onto an impossible outcome"
        );
    }
}

impl GeneralizedTableau<ActiveDormant<DenseState>> {
    /// The amplitudes of `|ψ⟩` in the computational basis (bit `q` of an index
    /// is qubit `q`): exact when the global phase is tracked (see
    /// [`track_global_phase`](Self::track_global_phase)), otherwise up to a
    /// global phase, since the tableau does not determine the Clifford's.
    /// `O(n² 2ⁿ)` time and `2ⁿ` memory, so only for small `n`.
    pub fn state_vector(&self) -> Vec<Complex64> {
        let n = self.num_qubits();
        assert!(n <= 30, "a dense state vector of {n} qubits is too large");
        // |χ⟩ = |φ⟩ ⊗ |0…0⟩, with axis j of φ on virtual qubit active[j].
        let (active, phi) = (self.state.active(), self.state.phi().amplitudes());
        let mut v = vec![Complex64::new(0.0, 0.0); 1usize << n];
        for (alpha, &amp) in phi.iter().enumerate() {
            let i: usize = active
                .iter()
                .enumerate()
                .map(|(j, &q)| ((alpha >> j) & 1) << q)
                .sum();
            v[i] = amp;
        }
        self.tableau.apply_to(&mut v);
        if let Some(rotation) = self.phase_correction(&v) {
            v.iter_mut().for_each(|a| *a *= rotation);
        }
        v
    }
}
