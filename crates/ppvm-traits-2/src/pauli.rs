// SPDX-FileCopyrightText: 2026 The PPVM Authors
// SPDX-License-Identifier: Apache-2.0

/// A single-qubit Pauli symbol — the site alphabet of an ordinary packed Pauli
/// word (`Word<Site = Pauli>`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Pauli {
    /// Identity `I`.
    I,
    /// Pauli `X`.
    X,
    /// Pauli `Y`.
    Y,
    /// Pauli `Z`.
    Z,
}

impl Pauli {
    /// Symplectic `[x, z]` bits: `I = [0, 0]`, `X = [1, 0]`, `Z = [0, 1]`,
    /// `Y = [1, 1]`. Up to phase, multiplying by this Pauli XORs them into a site.
    #[inline]
    pub const fn xz_bits(self) -> [bool; 2] {
        match self {
            Pauli::I => [false, false],
            Pauli::X => [true, false],
            Pauli::Y => [true, true],
            Pauli::Z => [false, true],
        }
    }
}
