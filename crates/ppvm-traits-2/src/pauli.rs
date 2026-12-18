// SPDX-FileCopyrightText: 2026 The PPVM Authors
// SPDX-License-Identifier: Apache-2.0

/// A single-qubit Pauli symbol — the site alphabet of an ordinary packed Pauli
/// word (`Word<Site = Pauli>`). The discriminant is the packed code `x | (z << 1)`.
#[repr(u8)]
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Pauli {
    /// Identity `I`.
    I = 0b00,
    /// Pauli `X`.
    X = 0b01,
    /// Pauli `Z`.
    Z = 0b10,
    /// Pauli `Y`.
    Y = 0b11,
}

impl Pauli {
    /// Packed X/Z code in I, X, Z, Y order. Noise channels use I, X, Y, Z order.
    #[inline]
    pub const fn code(self) -> u8 {
        self as u8
    }

    /// Symplectic `[x, z]` bits: `I = [0, 0]`, `X = [1, 0]`, `Z = [0, 1]`,
    /// `Y = [1, 1]`. Up to phase, multiplying by this Pauli XORs them into a site.
    #[inline]
    pub const fn xz_bits(self) -> [bool; 2] {
        Self::xz_from_code(self.code())
    }

    /// Extract the low X and Z bits of a packed site code.
    #[inline]
    pub const fn xz_from_code(code: u8) -> [bool; 2] {
        [code & 1 != 0, code & 2 != 0]
    }

    /// Decode a site's symplectic bits in the same order as [`Self::xz_bits`].
    pub const fn from_xz_bits(x: bool, z: bool) -> Self {
        const BY_CODE: [Pauli; 4] = [Pauli::I, Pauli::X, Pauli::Z, Pauli::Y];
        BY_CODE[x as usize | ((z as usize) << 1)]
    }

    /// Uppercase letter used in Pauli words.
    pub const fn as_char(self) -> char {
        b"IXZY"[self.code() as usize] as char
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
    fn discriminants_match_packed_bits() {
        for (code, pauli) in [Pauli::I, Pauli::X, Pauli::Z, Pauli::Y]
            .into_iter()
            .enumerate()
        {
            assert_eq!(pauli.code(), code as u8);
            assert_eq!(pauli.xz_bits(), [code & 1 != 0, code & 2 != 0]);
        }
    }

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
