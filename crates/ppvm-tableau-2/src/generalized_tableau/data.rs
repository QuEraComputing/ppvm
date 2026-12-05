// SPDX-FileCopyrightText: 2026 The PPVM Authors
// SPDX-License-Identifier: Apache-2.0

use std::f64::consts::{FRAC_PI_2, FRAC_PI_4};

use rand::SeedableRng;
use rand::rngs::SmallRng;

use num_complex::Complex64;
use ppvm_traits_2::{Clifford, Pauli};

use super::phase::GlobalPhase;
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
    /// The global phase of `|ψ⟩`, if tracked (see `phase`).
    pub(super) phase: GlobalPhase,
    /// Set while an operation runs the gates it is built from, so only the
    /// operation as a whole updates the tracked phase.
    pub(super) phase_paused: bool,
    /// Set when the tracked reference amplitude became small, so the next
    /// update first moves it to a likelier basis state.
    pub(super) pending_reanchor: bool,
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

    fn with_rng(n: usize, rng: SmallRng) -> Self {
        Self {
            tableau: InverseTableau::new(n),
            state: V::new(n),
            status: vec![QubitStatus::Live; n],
            rng,
            phase: GlobalPhase::Off,
            phase_paused: false,
            pending_reanchor: false,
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
    ///
    /// A Clifford angle (a multiple of π/2, see [`quarter_turns`]) is applied as
    /// a Clifford on the tableau, so it never activates a virtual qubit.
    pub(super) fn rz_product(&mut self, qubits: &[usize], theta: f64) {
        if let Some(k) = quarter_turns(theta) {
            self.rz_product_clifford(qubits, k);
            return;
        }
        let (s, c) = (theta / 2.0).sin_cos();
        self.rotate_z(qubits, Complex64::new(c, 0.0), Complex64::new(0.0, -s));
    }

    /// `exp(−i kπ/4 ∏ Z_q) = e^{−ikπ/4} · S_Pᵏ`, where `S_P = diag(1, i)` acts on
    /// the parity `P` of `qubits`. `S_Pᵏ` goes to the tableau (CX gathers the
    /// parity onto the last qubit, `S`, `Z` or `S†` phases it, CX scatters it
    /// back), and the phase `e^{−ikπ/4}` to `|χ⟩`, as the non-Clifford path
    /// would. Inactive qubits are dropped, as in [`rotate_z`](Self::rotate_z).
    fn rz_product_clifford(&mut self, qubits: &[usize], k: i64) {
        let live: Vec<usize> = qubits
            .iter()
            .copied()
            .filter(|&q| !self.is_inactive(q))
            .collect();
        if live.is_empty() && !qubits.is_empty() {
            return;
        }
        if let Some((&last, rest)) = live.split_last() {
            let r = k.rem_euclid(4);
            if r != 0 {
                for &q in rest {
                    self.cnot(q, last);
                }
                match r {
                    1 => self.s(last),
                    2 => self.z(last),
                    _ => self.s_dag(last),
                }
                for &q in rest.iter().rev() {
                    self.cnot(q, last);
                }
            }
        }
        let phase = Complex64::from_polar(1.0, -(k.rem_euclid(8) as f64) * FRAC_PI_4);
        self.state.scale(phase);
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

/// Rotation angles within this many quarter turns of a multiple of π/2 are
/// applied as Cliffords. Absorbs rounding (e.g. from `θ = π/2` computed as a
/// product); a deliberate over-rotation smaller than this is treated as the
/// Clifford.
pub(super) const CLIFFORD_ANGLE_TOLERANCE: f64 = 1e-12;

/// `θ / (π/2)` when it is an integer up to [`CLIFFORD_ANGLE_TOLERANCE`].
pub(super) fn quarter_turns(theta: f64) -> Option<i64> {
    let q = theta / FRAC_PI_2;
    let r = q.round();
    (r.abs() < 1e15 && (q - r).abs() <= CLIFFORD_ANGLE_TOLERANCE).then_some(r as i64)
}
