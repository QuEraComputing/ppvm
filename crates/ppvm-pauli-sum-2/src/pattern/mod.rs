// SPDX-FileCopyrightText: 2026 The PPVM Authors
// SPDX-License-Identifier: Apache-2.0

mod data;
mod display;
mod enumerate;
mod matches;
pub(crate) use data::{Decorated, OpPattern};
pub(crate) use matches::matches_decorations;
mod parse;

pub use data::{PatternSite, PauliPattern};
pub use enumerate::EnumMatchesPauliPattern;
pub use parse::PatternParseError;
