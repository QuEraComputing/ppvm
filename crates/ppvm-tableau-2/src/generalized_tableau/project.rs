// SPDX-FileCopyrightText: 2026 The PPVM Authors
// SPDX-License-Identifier: Apache-2.0

//! Post-selected Z measurement.

use std::fmt;

use super::GeneralizedTableau;
use crate::VirtualState;

/// [`GeneralizedTableau::project`] was asked for an outcome with probability
/// below `tol`. The state is left as it was before the call.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ImpossibleOutcome {
    pub outcome: Option<bool>,
    pub prob: f64,
    pub tol: f64,
}

impl fmt::Display for ImpossibleOutcome {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let outcome = match self.outcome {
            Some(false) => "0",
            Some(true) => "1",
            None => "lost",
        };
        write!(
            f,
            "cannot project onto outcome {outcome}: its probability {:e} is below tol = {:e}",
            self.prob, self.tol
        )
    }
}

impl std::error::Error for ImpossibleOutcome {}

impl<V: VirtualState> GeneralizedTableau<V> {
    /// Collapse `q` onto `outcome`, as [`measure`](ppvm_traits_2::Measure::measure)
    /// would report it (`None` for lost), and return its probability. Chaining
    /// it gives `P(z) = ∏_i P(z_i | z_<i)`.
    ///
    /// Loss is classical: `None` has probability 1 on a lost qubit and 0 on a
    /// live one, and `Some(_)` has probability 0 on a lost qubit. A leaked
    /// qubit gives its pinned bit with probability 1.
    ///
    /// `tol` must be in `(0, 1]`. Returns [`ImpossibleOutcome`], leaving the
    /// state untouched, if `P(outcome) < tol`.
    pub fn project(
        &mut self,
        q: usize,
        outcome: Option<bool>,
        tol: f64,
    ) -> Result<f64, ImpossibleOutcome> {
        debug_assert!(tol > 0.0 && tol <= 1.0, "tol must be in (0, 1], got {tol}");
        let impossible = |prob| Err(ImpossibleOutcome { outcome, prob, tol });
        let m = match (self.is_lost(q), outcome) {
            (true, None) => return Ok(1.0),
            (true, Some(_)) | (false, None) => return impossible(0.0),
            (false, Some(m)) => m,
        };
        let [w0, w1] = self.z_weights(q);
        let prob = if m { w1 } else { w0 } / (w0 + w1);
        if prob < tol {
            return impossible(prob);
        }
        self.collapse(q, m);
        Ok(prob)
    }
}

#[cfg(test)]
mod tests {
    use ppvm_traits_2::{Clifford, LeakageChannel, LossChannel, Measure, RotationOne, TGate};

    use super::*;
    use crate::{ActiveDormant, DenseState};

    type Sim = GeneralizedTableau<ActiveDormant<DenseState>>;

    const TOL: f64 = 1e-12;

    /// An entangled non-Clifford state on three qubits.
    fn magic_state(seed: u64) -> Sim {
        let mut s = Sim::new_with_seed(3, seed);
        s.rx(0, 1.1);
        s.h(1);
        s.t(1);
        s.cx(1, 2);
        s.rx(2, 0.4);
        s.cx(0, 1);
        s
    }

    /// Chained probabilities of all bitstrings sum to 1; impossible ones fail.
    #[test]
    fn chained_probabilities_sum_to_one() {
        let s = magic_state(0);
        let total: f64 = (0..8usize)
            .map(|z| {
                let mut f = s.fork(None);
                (0..3)
                    .map(|q| f.project(q, Some(z >> q & 1 == 1), TOL).unwrap_or(0.0))
                    .product::<f64>()
            })
            .sum();
        assert!((total - 1.0).abs() < 1e-12, "{total}");
    }

    /// After projecting, the outcome is deterministic, and a second projection
    /// onto the other outcome fails without touching the state.
    #[test]
    fn projection_collapses_and_rejects_the_opposite_outcome() {
        let mut s = magic_state(0);
        let p = s.project(0, Some(true), TOL).unwrap();
        assert!(p > 0.0 && p < 1.0);
        assert!((s.project(0, Some(true), TOL).unwrap() - 1.0).abs() < 1e-12);
        let before = s.clone();
        let err = s.project(0, Some(false), TOL).unwrap_err();
        assert_eq!(err.outcome, Some(false));
        assert!(err.prob < TOL);
        assert_eq!(format!("{s:?}"), format!("{before:?}"));
    }

    /// Loss is classical, and a leaked qubit reads its pinned bit for sure.
    #[test]
    fn lost_and_leaked_qubits() {
        let mut s = magic_state(0);
        s.loss_channel(0, 1.0);
        s.leakage_channel(1, 0.0, 1.0);
        assert_eq!(s.project(0, None, TOL), Ok(1.0));
        for m in [false, true] {
            let err = s.project(0, Some(m), TOL).unwrap_err();
            assert_eq!(err.prob, 0.0);
        }
        assert_eq!(s.project(1, None, TOL).unwrap_err().prob, 0.0);
        assert!(s.project(1, Some(false), TOL).is_err());
        assert!((s.project(1, Some(true), TOL).unwrap() - 1.0).abs() < 1e-12);
        assert_eq!(s.measure(1), Some(true));
    }
}
