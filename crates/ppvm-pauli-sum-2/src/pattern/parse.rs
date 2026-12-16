// SPDX-FileCopyrightText: 2026 The PPVM Authors
// SPDX-License-Identifier: Apache-2.0

use std::fmt;
use std::iter::Peekable;
use std::str::{Chars, FromStr};

use super::data::{Decorated, PauliPattern};
use crate::SiteSet;

/// A typed Pauli-pattern parse failure.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum PatternParseError {
    ExpectedAtom,
    InvalidAlternation,
    EmptyAlternation,
    ExpectedDecoration,
    ExpectedCount,
    InvalidCount,
    InvalidCountCharacter(char),
    UnclosedAlternation,
    UnclosedCount,
}

impl fmt::Display for PatternParseError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::ExpectedAtom => f.write_str("expected I, X, Y, Z, L, '_', or '['"),
            Self::UnclosedAlternation => f.write_str("expected ']'"),
            Self::UnclosedCount => f.write_str("expected '}'"),
            Self::InvalidAlternation => {
                f.write_str("expected I, X, Y, Z, L, or ']' in alternation")
            }
            Self::EmptyAlternation => f.write_str("empty alternation"),
            Self::ExpectedDecoration => {
                f.write_str("expected '*', '{count}', or an absolute position")
            }
            Self::ExpectedCount => f.write_str("expected a decimal count"),
            Self::InvalidCount => f.write_str("pattern number does not fit usize"),
            Self::InvalidCountCharacter(ch) => {
                write!(f, "expected a digit or '}}' after '{{', found '{ch}'")
            }
        }
    }
}

impl std::error::Error for PatternParseError {}

impl PauliPattern {
    /// Parse atoms `I`, `X`, `Y`, `Z`, `L` (lost), `_` (any site, `[IXYZL]`), or
    /// `[XZ]` alternatives. `?` adds identity (not loss), so `[XYZ]?` is `[IXYZ]`.
    /// Each atom needs `*`, `{count}`, or a zero-based position. Stars match
    /// greedily without backtracking. Unspecified sites must be I.
    ///
    /// ```
    /// use ppvm_pauli_sum_2::{PauliPattern, PauliSum};
    /// let pattern = "Z?*".parse::<PauliPattern>().unwrap();
    /// let mut sum = PauliSum::<f64>::new(2);
    /// sum += ("IZ", 0.5);
    /// assert_eq!(sum.trace(&pattern), 0.5);
    /// ```
    pub fn parse(input: impl AsRef<str>) -> Result<Self, PatternParseError> {
        let mut chars = input.as_ref().trim().chars().peekable();
        let mut patterns = Vec::new();
        while chars.peek().is_some() {
            let mut op = parse_atom(&mut chars)?;
            if chars.next_if_eq(&'?').is_some() {
                op = op | SiteSet::I;
            }
            match chars.peek().copied() {
                Some('*') => {
                    chars.next();
                    patterns.push(Decorated::Star(op));
                }
                Some('{') => {
                    chars.next();
                    patterns.push(Decorated::Repeat(op, parse_count(&mut chars, true)?));
                }
                Some(ch) if ch.is_ascii_digit() => {
                    patterns.push(Decorated::Position(op, parse_count(&mut chars, false)?));
                }
                _ => return Err(PatternParseError::ExpectedDecoration),
            }
        }
        Ok(Self::from_decorations(patterns))
    }
}

impl FromStr for PauliPattern {
    type Err = PatternParseError;

    fn from_str(input: &str) -> Result<Self, Self::Err> {
        Self::parse(input)
    }
}

fn parse_atom(chars: &mut Peekable<Chars<'_>>) -> Result<SiteSet, PatternParseError> {
    match chars.next() {
        Some('_') => Ok(SiteSet::ANY),
        Some('[') => parse_alternation(chars),
        Some(ch) => letter_set(ch).ok_or(PatternParseError::ExpectedAtom),
        None => Err(PatternParseError::ExpectedAtom),
    }
}

fn letter_set(ch: char) -> Option<SiteSet> {
    match ch {
        'I' => Some(SiteSet::I),
        'X' => Some(SiteSet::X),
        'Y' => Some(SiteSet::Y),
        'Z' => Some(SiteSet::Z),
        'L' => Some(SiteSet::L),
        _ => None,
    }
}

/// `[..]` is the union of its letters.
fn parse_alternation(chars: &mut Peekable<Chars<'_>>) -> Result<SiteSet, PatternParseError> {
    let mut set = SiteSet(0);
    loop {
        match chars.next() {
            Some(']') if set.0 == 0 => return Err(PatternParseError::EmptyAlternation),
            Some(']') => return Ok(set),
            Some(ch) => {
                set = set | letter_set(ch).ok_or(PatternParseError::InvalidAlternation)?;
            }
            None => return Err(PatternParseError::UnclosedAlternation),
        }
    }
}

fn parse_count(chars: &mut Peekable<Chars<'_>>, braced: bool) -> Result<usize, PatternParseError> {
    let mut number = 0usize;
    let mut has_digit = false;
    let mut closed = !braced;
    while let Some(ch) = chars.peek().copied() {
        if ch.is_ascii_digit() {
            let digit = (ch as u8 - b'0') as usize;
            number = number
                .checked_mul(10)
                .and_then(|value| value.checked_add(digit))
                .ok_or(PatternParseError::InvalidCount)?;
            has_digit = true;
            chars.next();
        } else if braced && ch == '}' {
            chars.next();
            closed = true;
            break;
        } else if braced {
            return Err(PatternParseError::InvalidCountCharacter(ch));
        } else {
            break;
        }
    }
    if !has_digit {
        return Err(PatternParseError::ExpectedCount);
    }
    if !closed {
        return Err(PatternParseError::UnclosedCount);
    }
    Ok(number)
}
