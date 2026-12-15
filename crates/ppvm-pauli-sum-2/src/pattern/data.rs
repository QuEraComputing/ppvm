// SPDX-FileCopyrightText: 2026 The PPVM Authors
// SPDX-License-Identifier: Apache-2.0

use crate::SiteSet;

/// One atom of a parsed pattern: the [`SiteSet`] it accepts at a site, plus
/// how many sites it covers.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) enum Decorated {
    Position(SiteSet, usize),
    Star(SiteSet),
    Repeat(SiteSet, usize),
}

/// A Pauli-word pattern. See [`PauliPattern::parse`] for the grammar.
/// Dereferences to [`crate::Pattern`] for use with [`crate::Sum::trace`].
/// Lost sites match only atoms containing `L` (including `_`).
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
