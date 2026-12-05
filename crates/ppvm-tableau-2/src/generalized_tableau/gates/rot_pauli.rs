// SPDX-FileCopyrightText: 2026 The PPVM Authors
// SPDX-License-Identifier: Apache-2.0

use ppvm_traits_2::{Pauli, RotationPauli};

use super::super::GeneralizedTableau;
use crate::VirtualState;

/// `exp(−i θ/2 ⊗ P_q)`: each factor is mapped to `Z` by a physical Clifford,
/// so the product is a `Z` product on the same qubits.
impl<V: VirtualState> RotationPauli<f64> for GeneralizedTableau<V> {
    fn rotate_pauli(&mut self, factors: &[(Pauli, usize)], theta: f64) {
        let factors: Vec<(Pauli, usize)> = factors
            .iter()
            .copied()
            .filter(|&(axis, _)| axis != Pauli::I)
            .collect();
        for (i, &(_, q)) in factors.iter().enumerate() {
            assert!(
                !factors[..i].iter().any(|&(_, r)| r == q),
                "qubit {q} repeated in a Pauli product"
            );
        }
        let live: Vec<(Pauli, usize)> = factors
            .iter()
            .copied()
            .filter(|&(_, q)| !self.is_inactive(q))
            .collect();
        self.track_rotation(&live, theta);
        self.untracked(|s| {
            for &(axis, q) in &factors {
                s.axis_to_z(axis, q);
            }
            let qubits: Vec<usize> = factors.iter().map(|&(_, q)| q).collect();
            s.rz_product(&qubits, theta);
            for &(axis, q) in factors.iter().rev() {
                s.z_to_axis(axis, q);
            }
        });
    }
}
