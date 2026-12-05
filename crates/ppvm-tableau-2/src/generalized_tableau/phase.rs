// SPDX-FileCopyrightText: 2026 The PPVM Authors
// SPDX-License-Identifier: Apache-2.0

//! Global phase tracking.
//!
//! The tableau determines the Clifford `C` in `|ψ⟩ = C |χ⟩` only up to a
//! global phase, so the representation cannot say what `|ψ⟩`'s global phase
//! is. When tracking is on, the simulator follows one amplitude of `|ψ⟩`
//! exactly instead: a reference basis state `x` and `a = ⟨x|ψ⟩`. The
//! representation then fixes everything else, and
//! [`state_vector`](GeneralizedTableau::state_vector) is rotated so its entry
//! at `x` has `a`'s phase.
//!
//! Each operation updates `(x, a)` from its matrix, before the representation
//! changes:
//! - Monomial gates (`X`, `Y`, `Z`, `S`, `CX`, `CZ`, `CY`, `T`, rotations about
//!   `Z` products) map `x` to one basis state with a known factor.
//! - Other gates mix `x` with one other basis state `x ⊕ m`, so they need the
//!   ratio `⟨x⊕m|ψ⟩ / ⟨x|ψ⟩`, which does not depend on the global phase and so
//!   can be read off the representation (see
//!   [`amplitude_ratio`](GeneralizedTableau::amplitude_ratio)). The reference
//!   moves to whichever of the two keeps the larger amplitude.
//! - Projections keep `x` if it survives, renormalizing `a`; otherwise the
//!   reference moves to a likely surviving basis state.
//!
//! Representation changes (queries, [`trim_active`](GeneralizedTableau::trim_active))
//! leave `|ψ⟩` unchanged and so do not touch the reference. Loss and leakage
//! have no defined effect on the phase; they end tracking (see
//! [`global_phase_lost`](GeneralizedTableau::global_phase_lost)).

use num_complex::Complex64;
use ppvm_traits_2::{Clifford, CliffordGate, Pauli};

use super::GeneralizedTableau;
use crate::VirtualState;

/// The reference amplitude is moved to a likelier basis state when its
/// probability falls below this, so ratios stay well conditioned.
const MIN_REFERENCE_PROBABILITY: f64 = 1e-10;

/// Whether and how the global phase is tracked.
#[derive(Clone, Debug, PartialEq)]
pub(super) enum GlobalPhase {
    /// Not tracked: the default.
    Off,
    /// `⟨basis|ψ⟩ = amplitude`, exactly; `basis[q]` is qubit `q`'s bit.
    Tracked {
        basis: Vec<bool>,
        amplitude: Complex64,
    },
    /// Was tracked until an operation without a defined effect on the phase
    /// (loss or leakage) ran.
    Lost,
}

type Matrix2 = [[Complex64; 2]; 2];

fn c(re: f64, im: f64) -> Complex64 {
    Complex64::new(re, im)
}

/// The matrix of a one-qubit named Clifford (see [`CliffordGate`]).
fn clifford_matrix(gate: CliffordGate) -> Matrix2 {
    let (o, l, i) = (c(0.0, 0.0), c(1.0, 0.0), c(0.0, 1.0));
    let r = c(std::f64::consts::FRAC_1_SQRT_2, 0.0);
    let (p, m) = (c(0.5, 0.5), c(0.5, -0.5));
    match gate {
        CliffordGate::X => [[o, l], [l, o]],
        CliffordGate::Y => [[o, -i], [i, o]],
        CliffordGate::Z => [[l, o], [o, -l]],
        CliffordGate::H => [[r, r], [r, -r]],
        CliffordGate::S => [[l, o], [o, i]],
        CliffordGate::SDag => [[l, o], [o, -i]],
        CliffordGate::SqrtX => [[p, m], [m, p]],
        CliffordGate::SqrtXDag => [[m, p], [p, m]],
        CliffordGate::SqrtY => [[p, -p], [p, p]],
        CliffordGate::SqrtYDag => [[m, m], [-m, m]],
        CliffordGate::Cnot | CliffordGate::Cz | CliffordGate::Cy => {
            unreachable!("{gate:?} is a two-qubit gate")
        }
    }
}

/// `P|y⟩ = f·|y ⊕ m⟩` for the Pauli string `P` over `factors`: returns `f`.
fn pauli_factor(factors: &[(Pauli, usize)], y: &[bool]) -> Complex64 {
    let mut f = c(1.0, 0.0);
    for &(p, q) in factors {
        match p {
            Pauli::I | Pauli::X => {}
            Pauli::Y => f *= if y[q] { c(0.0, -1.0) } else { c(0.0, 1.0) },
            Pauli::Z => {
                if y[q] {
                    f = -f;
                }
            }
        }
    }
    f
}

impl<V: VirtualState> GeneralizedTableau<V> {
    /// Start tracking the global phase of `|ψ⟩` (see the module docs), from
    /// the convention that the amplitude of a likely basis state is real and
    /// positive now: for `|0…0⟩`, that `⟨0…0|ψ⟩ = 1`. Afterwards every gate's
    /// global phase counts, with the conventional matrices (see
    /// [`CliffordGate`]; rotations are `exp(−i θ/2 P)`, and
    /// [`apply_global_phase`](Self::apply_global_phase) adds a phase).
    ///
    /// Gates that mix basis states (`H`, `√X`, `√Y`, rotations about axes other
    /// than `Z`) and projections that remove the reference cost a query of
    /// `O(n (n² + 2^k))` each, for `k` active qubits. Lost or leaked qubits end
    /// tracking.
    pub fn track_global_phase(&mut self) {
        if self.status.iter().any(|s| s.is_inactive()) {
            self.phase = GlobalPhase::Lost;
            return;
        }
        let (basis, probability) = self.likely_basis_state(None);
        self.phase = GlobalPhase::Tracked {
            basis,
            amplitude: c(probability.sqrt(), 0.0),
        };
    }

    /// Stop tracking the global phase.
    pub fn stop_tracking_global_phase(&mut self) {
        self.phase = GlobalPhase::Off;
    }

    /// Whether the global phase is tracked (and not lost).
    pub fn global_phase_tracked(&self) -> bool {
        matches!(self.phase, GlobalPhase::Tracked { .. })
    }

    /// Whether tracking ended because of loss or leakage.
    pub fn global_phase_lost(&self) -> bool {
        self.phase == GlobalPhase::Lost
    }

    /// The tracked reference: a basis state (bit `q` is qubit `q`) and `|ψ⟩`'s
    /// exact amplitude there. `None` unless the phase is tracked.
    pub fn reference_amplitude(&self) -> Option<(&[bool], Complex64)> {
        match &self.phase {
            GlobalPhase::Tracked { basis, amplitude } => Some((basis, *amplitude)),
            _ => None,
        }
    }

    /// `|ψ⟩ ← e^{iθ} |ψ⟩`. Only observable through the tracked phase, so a
    /// no-op when it is not tracked.
    pub fn apply_global_phase(&mut self, theta: f64) {
        if let GlobalPhase::Tracked { amplitude, .. } = &mut self.phase {
            *amplitude *= Complex64::from_polar(1.0, theta);
        }
    }

    /// `⟨x⊕m|ψ⟩ / ⟨x|ψ⟩` for the basis state `x = basis` and the bits `flips`
    /// of `m`, which must be distinct and nonempty. `None` when `⟨x|ψ⟩` is
    /// (numerically) zero. Independent of the global phase, so exact without
    /// tracking. Leaves the state unchanged; costs `O(n (n² + 2^k))`.
    ///
    /// CNOTs from one flipped bit `p` to the others map `x` and `x ⊕ m` to two
    /// basis states differing only in `p`, without phases. Projecting the
    /// other qubits onto their bits leaves `p` in the pure state
    /// `∝ ⟨x'_{p=0}|ψ'⟩|0⟩ + ⟨x'_{p=1}|ψ'⟩|1⟩`, whose Bloch vector gives the ratio.
    pub fn amplitude_ratio(&self, basis: &[bool], flips: &[usize]) -> Option<Complex64> {
        let n = self.num_qubits();
        assert_eq!(basis.len(), n, "one bit per qubit is required");
        let (&p, rest) = flips.split_first().expect("no bits to flip");
        let mut f = self.untracked_copy();
        let mut x = basis.to_vec();
        for &j in rest {
            assert!(j != p && j < n, "bad flipped bit {j}");
            f.cnot(p, j);
            x[j] ^= x[p];
        }
        for q in (0..n).filter(|&q| q != p) {
            if f.project_z(q, x[q]) == 0.0 {
                return None;
            }
        }
        let ex = f.expectation(&[(Pauli::X, p)]);
        let ey = f.expectation(&[(Pauli::Y, p)]);
        let ez = f.expectation(&[(Pauli::Z, p)]);
        // ρ = (I + ex X + ey Y + ez Z)/2: ρ₁₀/ρ₀₀ = (ex + i ey)/(1 + ez) is
        // ⟨…1⟩/⟨…0⟩, and ρ₀₁/ρ₁₁ = (ex − i ey)/(1 − ez) its inverse.
        let (num, den) = if x[p] {
            (c(ex, -ey), 1.0 - ez)
        } else {
            (c(ex, ey), 1.0 + ez)
        };
        (den > 1e-12).then(|| num / den)
    }

    /// A copy whose global phase is not tracked, for queries that change it.
    fn untracked_copy(&self) -> Self {
        let mut f = self.clone();
        f.phase = GlobalPhase::Off;
        f
    }

    /// A likely basis state of `|ψ⟩` (each bit the likelier outcome given the
    /// previous ones) and its probability. With `Some((q, m))`, of `|ψ⟩`
    /// projected onto outcome `m` of `Z_q`, which must be possible; the
    /// probability is then within the projected state.
    fn likely_basis_state(&self, given: Option<(usize, bool)>) -> (Vec<bool>, f64) {
        let mut f = self.untracked_copy();
        if let Some((q, m)) = given {
            f.project_z(q, m);
        }
        let mut probability = 1.0;
        let bits = (0..f.num_qubits())
            .map(|q| {
                let [p0, p1] = f.z_probabilities(q);
                let bit = p1 > p0;
                probability *= p0.max(p1);
                f.project_z(q, bit);
                bit
            })
            .collect();
        (bits, probability)
    }

    /// Run `body` without tracking, for operations implemented by other
    /// tracked operations: the caller updates the phase once, for the whole.
    pub(super) fn untracked<R>(&mut self, body: impl FnOnce(&mut Self) -> R) -> R {
        let paused = std::mem::replace(&mut self.phase_paused, true);
        let result = body(self);
        self.phase_paused = paused;
        result
    }

    fn tracking(&self) -> bool {
        !self.phase_paused && matches!(self.phase, GlobalPhase::Tracked { .. })
    }

    /// Whether an update should run; first moves an unlikely reference.
    fn start_update(&mut self) -> bool {
        if !self.tracking() {
            return false;
        }
        self.reanchor_if_needed();
        self.tracking()
    }

    /// End tracking: an operation without a defined effect on the phase ran.
    pub(super) fn lose_global_phase(&mut self) {
        if self.phase != GlobalPhase::Off {
            self.phase = GlobalPhase::Lost;
        }
    }

    /// Update the reference for a named Clifford gate about to be applied.
    pub(super) fn track_clifford(&mut self, gate: CliffordGate, a: usize, b: usize) {
        if !self.start_update() {
            return;
        }
        let GlobalPhase::Tracked { basis, amplitude } = &mut self.phase else {
            return;
        };
        match gate {
            CliffordGate::Cnot => {
                if basis[a] {
                    basis[b] ^= true;
                }
            }
            CliffordGate::Cz => {
                if basis[a] && basis[b] {
                    *amplitude = -*amplitude;
                }
            }
            CliffordGate::Cy => {
                if basis[a] {
                    *amplitude *= if basis[b] { c(0.0, -1.0) } else { c(0.0, 1.0) };
                    basis[b] ^= true;
                }
            }
            one_qubit => self.track_unitary1_now(a, clifford_matrix(one_qubit)),
        }
    }

    /// Update the reference for a one-qubit unitary `u` about to act on `q`.
    pub(super) fn track_unitary1(&mut self, q: usize, u: Matrix2) {
        if self.start_update() {
            self.track_unitary1_now(q, u);
        }
    }

    fn track_unitary1_now(&mut self, q: usize, u: Matrix2) {
        let GlobalPhase::Tracked { basis, amplitude } = &self.phase else {
            return;
        };
        let b = usize::from(basis[q]);
        let (a, zero) = (*amplitude, c(0.0, 0.0));
        // ⟨x|u|ψ⟩ = u[b][b]·a + u[b][1−b]·⟨x⊕q|ψ⟩, and likewise at x ⊕ q.
        if u[b][1 - b] == zero && u[b][b] != zero {
            self.set_reference(None, a * u[b][b]);
            return;
        }
        if u[1 - b][1 - b] == zero && u[1 - b][b] != zero {
            self.set_reference(Some(&[q]), a * u[1 - b][b]);
            return;
        }
        let Some(r) = self.amplitude_ratio(basis, &[q]) else {
            self.lose_global_phase();
            return;
        };
        let other = a * r;
        let at_x = u[b][b] * a + u[b][1 - b] * other;
        let at_flip = u[1 - b][b] * a + u[1 - b][1 - b] * other;
        if at_x.norm_sqr() >= at_flip.norm_sqr() {
            self.set_reference(None, at_x);
        } else {
            self.set_reference(Some(&[q]), at_flip);
        }
    }

    /// Update the reference for `exp(−i θ/2 P)`, about to be applied, for the
    /// Pauli string `P` over `factors` (distinct qubits, no identities).
    pub(super) fn track_rotation(&mut self, factors: &[(Pauli, usize)], theta: f64) {
        if factors.is_empty() || !self.start_update() {
            return;
        }
        let GlobalPhase::Tracked { basis, amplitude } = &self.phase else {
            return;
        };
        let (s, co) = (theta / 2.0).sin_cos();
        let mi = c(0.0, -s);
        let flips: Vec<usize> = factors
            .iter()
            .filter(|&&(p, _)| matches!(p, Pauli::X | Pauli::Y))
            .map(|&(_, q)| q)
            .collect();
        let a = *amplitude;
        let fx = pauli_factor(factors, basis);
        if flips.is_empty() {
            // Diagonal: P|x⟩ = fx |x⟩.
            self.set_reference(None, a * (co + mi * fx));
            return;
        }
        let Some(r) = self.amplitude_ratio(basis, &flips) else {
            self.lose_global_phase();
            return;
        };
        let other = a * r;
        let mut y = basis.clone();
        for &q in &flips {
            y[q] ^= true;
        }
        let fy = pauli_factor(factors, &y);
        // ⟨x|P = conj(fx)⟨y| since P is Hermitian, and likewise for y.
        let at_x = co * a + mi * fx.conj() * other;
        let at_y = co * other + mi * fy.conj() * a;
        if at_x.norm_sqr() >= at_y.norm_sqr() {
            self.set_reference(None, at_x);
        } else {
            self.set_reference(Some(&flips), at_y);
        }
    }

    /// Update the reference for the projection onto outcome `m` of `Z_q`
    /// (probability `p > 0`, renormalized), about to happen.
    pub(super) fn track_projection(&mut self, q: usize, m: bool, p: f64) {
        if !self.start_update() {
            return;
        }
        let GlobalPhase::Tracked { basis, amplitude } = &self.phase else {
            return;
        };
        if basis[q] == m {
            self.set_reference(None, *amplitude / p.sqrt());
            return;
        }
        // The reference is projected away: move it to a likely survivor.
        let (target, _) = self.likely_basis_state(Some((q, m)));
        let flips: Vec<usize> = (0..target.len())
            .filter(|&j| target[j] != basis[j])
            .collect();
        let Some(r) = self.amplitude_ratio(basis, &flips) else {
            self.lose_global_phase();
            return;
        };
        let moved = *amplitude * r / p.sqrt();
        self.set_reference(Some(&flips), moved);
    }

    /// Set the reference amplitude, after flipping the bits `flips` of the
    /// reference basis state; then move it if it became unlikely.
    fn set_reference(&mut self, flips: Option<&[usize]>, value: Complex64) {
        let GlobalPhase::Tracked { basis, amplitude } = &mut self.phase else {
            return;
        };
        for &q in flips.unwrap_or(&[]) {
            basis[q] ^= true;
        }
        *amplitude = value;
        if value.norm_sqr() < MIN_REFERENCE_PROBABILITY {
            self.pending_reanchor = true;
        }
    }

    /// Move an unlikely reference to a likely basis state. Runs before the
    /// next update, when the state is the one the reference describes.
    fn reanchor_if_needed(&mut self) {
        if !std::mem::take(&mut self.pending_reanchor) || !self.tracking() {
            return;
        }
        let GlobalPhase::Tracked { basis, amplitude } = &self.phase else {
            return;
        };
        let (target, _) = self.likely_basis_state(None);
        let flips: Vec<usize> = (0..target.len())
            .filter(|&j| target[j] != basis[j])
            .collect();
        if flips.is_empty() {
            return;
        }
        match self.amplitude_ratio(basis, &flips) {
            Some(r) => {
                let moved = *amplitude * r;
                if let GlobalPhase::Tracked { basis, amplitude } = &mut self.phase {
                    *basis = target;
                    *amplitude = moved;
                }
            }
            None => self.lose_global_phase(),
        }
    }

    /// The phase that rotates `v` (the representation's state vector) onto
    /// the tracked phase, if tracked.
    pub(super) fn phase_correction(&self, v: &[Complex64]) -> Option<Complex64> {
        let GlobalPhase::Tracked { basis, amplitude } = &self.phase else {
            return None;
        };
        let index: usize = basis
            .iter()
            .enumerate()
            .map(|(q, &b)| usize::from(b) << q)
            .sum();
        let have = v[index];
        if have.norm_sqr() == 0.0 || amplitude.norm_sqr() == 0.0 {
            return None;
        }
        let rotation = *amplitude / have;
        Some(rotation / rotation.norm())
    }
}

#[cfg(test)]
mod tests {
    use ppvm_traits_2::{Clifford, RotationOne, TGate};

    use super::*;
    use crate::{ActiveDormant, DenseState};

    type Sim = GeneralizedTableau<ActiveDormant<DenseState>>;

    fn prepare() -> Sim {
        let mut s = Sim::new_with_seed(3, 0);
        s.track_global_phase();
        s.h(0);
        s.t(0);
        s.cnot(0, 1);
        s.rotate_1(Pauli::Y, 2, 0.7);
        s.sqrt_x(1);
        s
    }

    #[test]
    fn moving_the_reference_keeps_the_phase() {
        let mut moved = prepare();
        let mut kept = prepare();
        // Pretend the reference became unlikely: the next update moves it.
        moved.pending_reanchor = true;
        for s in [&mut moved, &mut kept] {
            s.s(2);
            s.h(1);
        }
        let (a, b) = (moved.state_vector(), kept.state_vector());
        for (x, y) in a.iter().zip(&b) {
            assert!((x - y).norm() < 1e-12, "{a:?} vs {b:?}");
        }
        assert!(!moved.pending_reanchor);
    }

    #[test]
    fn composite_operations_update_once() {
        // A Clifford-angle X rotation is built from H, S/Z/S† and CNOTs, but
        // only its own matrix counts: exp(−iπ/4 X) on |0⟩ = (|0⟩ − i|1⟩)/√2.
        let mut s = Sim::new_with_seed(1, 0);
        s.track_global_phase();
        s.rotate_1(Pauli::X, 0, std::f64::consts::FRAC_PI_2);
        let v = s.state_vector();
        let r = std::f64::consts::FRAC_1_SQRT_2;
        assert!((v[0] - c(r, 0.0)).norm() < 1e-12, "{v:?}");
        assert!((v[1] - c(0.0, -r)).norm() < 1e-12, "{v:?}");
    }
}
