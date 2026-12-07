// SPDX-FileCopyrightText: 2026 The PPVM Authors
// SPDX-License-Identifier: Apache-2.0

use ppvm_traits_2::{PauliBits, loss::LossInfo};

use super::data::{Decorated, PatternSite, PauliPattern, SiteSet};

impl PauliPattern {
    /// Build a pattern with `prefix` at absolute sites and a repeating tail.
    /// Explicit loss sets other than [`SiteSet::ANY`] require a fixed-width
    /// [`crate::Pattern`] instead and panic here.
    pub fn new(prefix: impl IntoIterator<Item = SiteSet>, tail: SiteSet) -> Self {
        let mut patterns: Vec<_> = prefix
            .into_iter()
            .enumerate()
            .map(|(position, set)| Decorated::Position(checked_set(set), position))
            .collect();
        patterns.push(Decorated::Star(checked_set(tail)));
        Self::from_decorations(patterns)
    }

    /// Build a pattern consisting of a single repeated atom.
    /// Explicit loss sets other than [`SiteSet::ANY`] panic; use [`crate::Pattern`].
    pub fn repeated(tail: SiteSet) -> Self {
        Self::from_decorations(vec![Decorated::Star(checked_set(tail))])
    }

    /// The zero-state contraction pattern, `Z?*`.
    pub fn zero_state() -> Self {
        Self::repeated(SiteSet::Z.union(SiteSet::I))
    }

    /// Whether `word` is accepted, using the original greedy matcher.
    pub fn matches<W>(&self, word: &W) -> bool
    where
        W: PauliBits + LossInfo,
        W::Site: PatternSite,
    {
        matches_decorations(self.decorations(), word)
    }
}

pub(crate) fn matches_decorations<W: PauliBits + LossInfo>(ops: &[Decorated], word: &W) -> bool {
    let mut position = 0;
    for decorated in ops {
        let matched = match decorated {
            Decorated::Position(op, target) => match_position(word, &mut position, *op, *target),
            Decorated::Star(op) => match_star(word, &mut position, *op),
            Decorated::Repeat(op, count) => match_repeat(word, &mut position, *op, *count),
        };
        if !matched {
            return false;
        }
    }
    while position < word.n_sites() {
        if !is_identity(word, position) {
            return false;
        }
        position += 1;
    }
    true
}

fn match_position<W>(word: &W, position: &mut usize, pattern: SiteSet, target: usize) -> bool
where
    W: PauliBits + LossInfo,
{
    if *position > target {
        return false;
    }
    while *position < target {
        if *position >= word.n_sites() || !is_identity(word, *position) {
            return false;
        }
        *position += 1;
    }
    if *position >= word.n_sites() || !accepts_at(pattern, word, *position) {
        return false;
    }
    *position += 1;
    true
}

fn match_star<W>(word: &W, position: &mut usize, pattern: SiteSet) -> bool
where
    W: PauliBits + LossInfo,
{
    if pattern == SiteSet::ANY {
        *position = word.n_sites();
        return true;
    }
    while *position < word.n_sites() && accepts_at(pattern, word, *position) {
        *position += 1;
    }
    true
}

fn match_repeat<W>(word: &W, position: &mut usize, pattern: SiteSet, count: usize) -> bool
where
    W: PauliBits + LossInfo,
{
    let Some(end) = position
        .checked_add(count)
        .filter(|&end| end <= word.n_sites())
    else {
        return false;
    };
    if pattern != SiteSet::ANY && !(*position..end).all(|site| accepts_at(pattern, word, site)) {
        return false;
    }
    *position = end;
    true
}

#[inline(always)]
fn is_identity<W: PauliBits + LossInfo>(word: &W, position: usize) -> bool {
    !word.is_lost(position) && word.pauli_code(position) == 0
}

#[inline(always)]
fn accepts_at<W: PauliBits + LossInfo>(pattern: SiteSet, word: &W, position: usize) -> bool {
    pattern.accepts_word(word, position)
}

/// Constructor sets must be non-empty and may only accept loss as `_`.
fn checked_set(set: SiteSet) -> SiteSet {
    assert!(
        !set.accepts_lost() || set == SiteSet::ANY,
        "use a fixed-width Pattern for explicit loss-site sets"
    );
    assert!(set.0 != 0, "a Pauli pattern site set cannot be empty");
    set
}
