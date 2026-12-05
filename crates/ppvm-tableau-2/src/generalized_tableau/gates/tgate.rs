// SPDX-FileCopyrightText: 2026 The PPVM Authors
// SPDX-License-Identifier: Apache-2.0

use num_complex::Complex64;
use ppvm_traits_2::TGate;

use super::super::GeneralizedTableau;
use crate::VirtualState;

/// `T = diag(1, ω) = ½(1 + ω)·I + ½(1 − ω)·Z` with `ω = e^{iπ/4}`, exact
/// including the global phase.
impl<V: VirtualState> TGate for GeneralizedTableau<V> {
    fn t(&mut self, q: usize) {
        self.diagonal_gate(q, std::f64::consts::FRAC_PI_4);
    }

    fn t_dag(&mut self, q: usize) {
        self.diagonal_gate(q, -std::f64::consts::FRAC_PI_4);
    }
}

impl<V: VirtualState> GeneralizedTableau<V> {
    /// `diag(1, e^{iφ})` on `q`.
    fn diagonal_gate(&mut self, q: usize, phi: f64) {
        if self.is_inactive(q) {
            return;
        }
        let (o, l, w) = (
            Complex64::new(0.0, 0.0),
            Complex64::new(1.0, 0.0),
            Complex64::from_polar(1.0, phi),
        );
        self.track_unitary1(q, [[l, o], [o, w]]);
        self.rotate_z(&[q], (1.0 + w) / 2.0, (1.0 - w) / 2.0);
    }
}
