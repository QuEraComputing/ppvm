// SPDX-FileCopyrightText: 2026 The PPVM Authors
// SPDX-License-Identifier: Apache-2.0

use ppvm_traits_2::{LossySite, Pauli};

pub use crate::readout::SiteSet;

/// Convert a word site to a Pauli.
///
/// Lost sites are represented by `None`. They fail ordinary atoms but retain
/// old's special behavior where `_` / `[XYZ]?` accepts every alphabet symbol.
pub trait PatternSite {
    fn to_pauli(self) -> Option<Pauli>;
}

impl PatternSite for Pauli {
    #[inline]
    fn to_pauli(self) -> Option<Pauli> {
        Some(self)
    }
}

impl PatternSite for LossySite<Pauli> {
    #[inline]
    fn to_pauli(self) -> Option<Pauli> {
        match self {
            LossySite::Present(pauli) => Some(pauli),
            LossySite::Lost => None,
        }
    }
}

impl SiteSet {
    pub(crate) const fn accepts_lost(self) -> bool {
        self.0 & Self::L.0 != 0
    }

    /// The `?` suffix: add identity. Legacy `[XYZ]?` also accepts loss, so it
    /// becomes [`SiteSet::ANY`] (the same atom as `_`), not [`SiteSet::LIVE`].
    pub(crate) const fn optional(self) -> Self {
        if self.0 == Self::NON_IDENTITY.0 {
            Self::ANY
        } else {
            self.union(Self::I)
        }
    }
}

/// One atom of a parsed pattern: the [`SiteSet`] it accepts at a site, plus
/// how many sites it covers. Only `_` (`SiteSet::ANY`) contains `L`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) enum Decorated {
    Position(SiteSet, usize),
    Star(SiteSet),
    Repeat(SiteSet, usize),
}

/// A stateful Pauli-word pattern compatible with the original grammar.
/// Dereferences to [`crate::Pattern`] for use with [`crate::Sum::trace`].
/// Ordinary atoms reject lost sites; `_` and `[XYZ]?` accept them.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct PauliPattern(pub(crate) crate::Pattern);

impl PauliPattern {
    pub(crate) fn from_decorations(ops: Vec<Decorated>) -> Self {
        Self(crate::Pattern {
            kind: crate::readout::PatternKind::Parsed(ops),
        })
    }

    pub(crate) fn decorations(&self) -> &[Decorated] {
        match &self.0.kind {
            crate::readout::PatternKind::Parsed(ops) => ops,
            crate::readout::PatternKind::Fixed(_) => unreachable!("PauliPattern is always parsed"),
        }
    }
}

// Keep Sum::trace(&Pattern) source-compatible, including inferred Vec conversions.
impl std::ops::Deref for PauliPattern {
    type Target = crate::Pattern;
    fn deref(&self) -> &Self::Target {
        &self.0
    }
}
