// SPDX-FileCopyrightText: 2026 The PPVM Authors
// SPDX-License-Identifier: Apache-2.0

use ppvm_traits_2::{ApplyGateRule, CliffordBatch, CliffordGate};

use super::super::GeneralizedTableau;
use crate::VirtualState;

/// Physical gates `C ← G·C` go to the tableau; `|χ⟩` is untouched. A gate on a
/// lost or leaked qubit is skipped, a two-qubit gate as a whole.
impl<V: VirtualState> ApplyGateRule for GeneralizedTableau<V> {
    type B = bool;

    fn apply1(&mut self, q: usize, rule: impl Fn(bool, bool) -> ([bool; 2], bool)) {
        if !self.is_inactive(q) {
            self.tableau.apply1(q, rule);
        }
    }

    fn apply2(&mut self, a: usize, b: usize, rule: impl Fn([bool; 4]) -> ([bool; 4], bool)) {
        if !self.is_inactive(a) && !self.is_inactive(b) {
            self.tableau.apply2(a, b, rule);
        }
    }

    fn apply_sign1(&mut self, q: usize, rule: impl Fn(bool, bool) -> ([bool; 2], bool)) {
        if !self.is_inactive(q) {
            self.tableau.apply_sign1(q, rule);
        }
    }

    /// Updates the tracked global phase, if any (see `phase`).
    fn before_gate(&mut self, gate: CliffordGate, a: usize, b: usize) {
        if !self.is_inactive(a) && !self.is_inactive(b) {
            self.track_clifford(gate, a, b);
        }
    }
}

impl<V: VirtualState> CliffordBatch for GeneralizedTableau<V> {}
