// SPDX-FileCopyrightText: 2026 The PPVM Authors
// SPDX-License-Identifier: Apache-2.0

use std::fmt;

use ppvm_traits_2::Pauli;

use super::data::{Decorated, PauliPattern, SiteSet};

/// One atom, spelled canonically. Letters print in packed-code order (X, Z, Y)
/// except `[XYZ]`, so every set the parser produces round-trips.
struct Atom(SiteSet);

impl fmt::Display for Atom {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let set = self.0;
        if set == SiteSet::ANY {
            return f.write_str("_");
        }
        debug_assert!(!set.accepts_lost(), "only `_` may accept loss");
        match set {
            SiteSet::I => return f.write_str("I"),
            SiteSet::NON_IDENTITY => return f.write_str("[XYZ]"),
            SiteSet::LIVE => return f.write_str("[IXYZ]"),
            _ => {}
        }
        let letters: String = [Pauli::X, Pauli::Z, Pauli::Y]
            .into_iter()
            .filter(|&pauli| set.accepts(pauli))
            .map(letter)
            .collect();
        let optional = if set.accepts(Pauli::I) { "?" } else { "" };
        if letters.len() == 1 {
            write!(f, "{letters}{optional}")
        } else {
            write!(f, "[{letters}]{optional}")
        }
    }
}

impl fmt::Display for Decorated {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Position(set, position) => write!(f, "{}{position}", Atom(*set)),
            Self::Star(set) => write!(f, "{}*", Atom(*set)),
            Self::Repeat(set, count) => write!(f, "{}{{{count}}}", Atom(*set)),
        }
    }
}

impl fmt::Display for PauliPattern {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        for decorated in self.decorations() {
            write!(f, "{decorated}")?;
        }
        Ok(())
    }
}

impl<S: AsRef<str>> From<S> for PauliPattern {
    fn from(value: S) -> Self {
        Self::parse(value).expect("Failed to parse Pauli pattern")
    }
}

fn letter(pauli: Pauli) -> char {
    match pauli {
        Pauli::I => 'I',
        Pauli::X => 'X',
        Pauli::Y => 'Y',
        Pauli::Z => 'Z',
    }
}
