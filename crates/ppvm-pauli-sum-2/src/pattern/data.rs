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

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum OpPattern {
    Identity,
    Single(Pauli),
    Double(Pauli, Pauli),
    AnyNonIdentity,
    SingleOrIdentity(Pauli),
    DoubleOrIdentity(Pauli, Pauli),
    AnyLivePauli,
    AnyPauliOrIdentity,
}

impl OpPattern {
    pub(crate) fn optional(self) -> Self {
        match self {
            Self::Single(pauli) => Self::SingleOrIdentity(pauli),
            Self::Double(left, right) => Self::DoubleOrIdentity(left, right),
            Self::AnyNonIdentity => Self::AnyPauliOrIdentity,
            other => other,
        }
    }

    pub(crate) fn accepts(self, pauli: Pauli) -> bool {
        self.site_set().accepts(pauli)
    }

    pub(crate) fn site_set(self) -> SiteSet {
        match self {
            Self::Identity => SiteSet::I,
            Self::Single(pauli) => SiteSet::from_pauli(pauli),
            Self::Double(a, b) => SiteSet::from_pauli(a).union(SiteSet::from_pauli(b)),
            Self::AnyNonIdentity => SiteSet::NON_IDENTITY,
            Self::SingleOrIdentity(pauli) => SiteSet::from_pauli(pauli).union(SiteSet::I),
            Self::DoubleOrIdentity(a, b) => SiteSet::from_pauli(a)
                .union(SiteSet::from_pauli(b))
                .union(SiteSet::I),
            Self::AnyLivePauli => SiteSet::NON_IDENTITY.union(SiteSet::I),
            Self::AnyPauliOrIdentity => SiteSet::ANY,
        }
    }
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) enum Decorated {
    Position(OpPattern, usize),
    Star(OpPattern),
    Repeat(OpPattern, usize),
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
