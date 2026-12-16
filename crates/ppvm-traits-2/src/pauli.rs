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

    /// Decode a site's symplectic bits in the same order as [`Self::xz_bits`].
    pub const fn from_xz_bits(x: bool, z: bool) -> Self {
        match (x, z) {
            (false, false) => Self::I,
            (true, false) => Self::X,
            (false, true) => Self::Z,
            (true, true) => Self::Y,
        }
    }

    /// Packed code used by [`crate::PauliBits::pauli_code`].
    pub const fn packed_code(self) -> u8 {
        let [x, z] = self.xz_bits();
        (x as u8) | ((z as u8) << 1)
    }

    /// Uppercase letter used in Pauli words.
    pub const fn as_char(self) -> char {
        match self {
            Self::I => 'I',
            Self::X => 'X',
            Self::Y => 'Y',
            Self::Z => 'Z',
        }
    }
}

impl TryFrom<char> for Pauli {
    type Error = char;

    fn try_from(ch: char) -> Result<Self, char> {
        match ch {
            'I' => Ok(Self::I),
            'X' => Ok(Self::X),
            'Y' => Ok(Self::Y),
            'Z' => Ok(Self::Z),
            other => Err(other),
        }
    }
}

impl std::fmt::Display for Pauli {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        use std::fmt::Write;
        f.write_char(self.as_char())
    }
}

#[cfg(test)]
mod tests {
    use super::Pauli;

    #[test]
    fn alphabet_round_trips() {
        for (p, ch) in [
            (Pauli::I, 'I'),
            (Pauli::X, 'X'),
            (Pauli::Y, 'Y'),
            (Pauli::Z, 'Z'),
        ] {
            let [x, z] = p.xz_bits();
            assert_eq!(Pauli::from_xz_bits(x, z), p);
            assert_eq!(Pauli::try_from(ch), Ok(p));
            assert_eq!(p.to_string(), ch.to_string());
        }
        for ch in ['L', '_', 'x'] {
            assert_eq!(Pauli::try_from(ch), Err(ch));
        }
    }
}
