// SPDX-FileCopyrightText: 2026 The PPVM Authors
// SPDX-License-Identifier: Apache-2.0

//! Readout by pattern: [`Sum::trace`] adds the coefficients of keys that a
//! per-site [`Pattern`] accepts. With `{I, Z}` on every site this is
//! `⟨0…0|O|0…0⟩`; conjugate by `X` first to read other basis states. `I`
//! denotes a live site, so lost sites only match patterns that accept `L`.

use std::ops::BitOr;

use num::Zero;

use crate::{Sum, pattern::Decorated};
use ppvm_traits_2::{PauliBits, Support, loss::LossInfo};
/// Accepted values for one site, from `I`, `X`, `Y`, `Z`, and lost (`L`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct SiteSet(pub(crate) u8);

impl SiteSet {
    // Bit `1 << code` for packed codes `0=I, 1=X, 2=Z, 3=Y`; bit 4 is lost.
    pub const I: Self = Self(1);
    pub const X: Self = Self(1 << 1);
    pub const Z: Self = Self(1 << 2);
    pub const Y: Self = Self(1 << 3);
    pub const L: Self = Self(1 << 4);
    pub const NON_IDENTITY: Self = Self(0b1110);
    /// Every live Pauli, `[IXYZ]`; unlike [`SiteSet::ANY`] it rejects loss.
    pub(crate) const LIVE: Self = Self(0b1111);
    pub const ANY: Self = Self(0b1_1111);

    pub const fn union(self, other: Self) -> Self {
        Self(self.0 | other.0)
    }

    pub const fn accepts(self, pauli: ppvm_traits_2::Pauli) -> bool {
        self.0 & Self::from_pauli(pauli).0 != 0
    }

    pub(crate) const fn from_pauli(pauli: ppvm_traits_2::Pauli) -> Self {
        use ppvm_traits_2::Pauli;
        Self(match pauli {
            Pauli::I => 1,
            Pauli::X => 2,
            Pauli::Z => 4,
            Pauli::Y => 8,
        })
    }

    /// Accepted live Paulis in I, X, Y, Z order; loss is not a Pauli.
    pub fn iter(self) -> impl Iterator<Item = ppvm_traits_2::Pauli> {
        use ppvm_traits_2::Pauli;
        [Pauli::I, Pauli::X, Pauli::Y, Pauli::Z]
            .into_iter()
            .filter(move |&p| self.accepts(p))
    }

    /// Whether the site's packed code (or loss) is in this set; no `Pauli` round-trip.
    #[inline]
    pub(crate) fn accepts_word<W: PauliBits + LossInfo>(self, word: &W, site: usize) -> bool {
        let value = if word.is_lost(site) {
            Self::L.0
        } else {
            1 << word.pauli_code(site)
        };
        self.0 & value != 0
    }
}

impl BitOr for SiteSet {
    type Output = Self;

    fn bitor(self, rhs: Self) -> Self {
        Self(self.0 | rhs.0)
    }
}

/// One accepted [`SiteSet`] per site; a word matches when every site does.
/// Build one from a `Vec<SiteSet>` in site order.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Pattern {
    pub(crate) kind: PatternKind,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) enum PatternKind {
    Fixed(Vec<SiteSet>),
    Parsed(Vec<crate::pattern::Decorated>),
}

impl Pattern {
    /// `{I, Z}` on every site: readout in the all-zero state.
    pub fn zero_state(n_sites: usize) -> Self {
        vec![SiteSet::I | SiteSet::Z; n_sites].into()
    }

    fn matches<W: PauliBits + LossInfo>(&self, word: &W) -> bool {
        match &self.kind {
            PatternKind::Fixed(sites) => sites
                .iter()
                .enumerate()
                .all(|(site, set)| set.accepts_word(word, site)),
            PatternKind::Parsed(ops) => crate::pattern::matches_decorations(ops, word),
        }
    }
}

/// One set per site, in site order.
impl From<Vec<SiteSet>> for Pattern {
    fn from(sites: Vec<SiteSet>) -> Self {
        Self {
            kind: PatternKind::Fixed(sites),
        }
    }
}

impl<S: Support, P> Sum<S, P>
where
    S::Key: PauliBits + LossInfo,
{
    /// Sum of the coefficients whose keys `pattern` accepts, or zero if none do.
    /// Accepts both fixed-width [`Pattern`] and parsed [`crate::PauliPattern`].
    /// Panics if a fixed-width pattern's width differs from the sum's.
    pub fn trace(&self, pattern: &Pattern) -> S::Coeff {
        let zero_state = match &pattern.kind {
            PatternKind::Fixed(sites) => {
                assert_eq!(
                    sites.len(),
                    self.n_sites(),
                    "pattern width must match sum width"
                );
                sites.iter().all(|set| *set == (SiteSet::I | SiteSet::Z))
            }
            PatternKind::Parsed(ops) => {
                matches!(
                    ops.as_slice(),
                    [Decorated::Star(set)] if *set == SiteSet::I | SiteSet::Z
                ) || matches!(ops.as_slice(),
                [Decorated::Repeat(set, count)] if *set == SiteSet::I | SiteSet::Z && *count == self.n_sites())
            }
        };
        let mut total = S::Coeff::zero();
        if zero_state {
            // Zero-state readout only depends on X support and loss, not Z.
            self.for_each_ref(|key, coeff| {
                if !key.has_x() && key.loss_weight() == 0 {
                    total += coeff;
                }
            });
        } else {
            self.for_each_ref(|key, coeff| {
                if pattern.matches(key) {
                    total += coeff;
                }
            });
        }
        total
    }
}
