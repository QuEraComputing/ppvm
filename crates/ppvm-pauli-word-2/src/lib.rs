// SPDX-FileCopyrightText: 2026 The PPVM Authors
// SPDX-License-Identifier: Apache-2.0

//! Packed Pauli words, explicit phases, and hashing utilities.

mod clifford;
mod column;
mod data;
mod hash;
mod pauli_parser;
mod product;
mod storage;

pub use column::PauliKeyColumn;
pub use data::PauliWord;
#[doc(hidden)]
pub use data::xor_bits2;
pub use hash::HashFinalize;
#[doc(hidden)]
pub use hash::hash_xz;
pub use storage::{DefaultStorage, PauliStorage};
#[doc(hidden)]
pub use storage::{plane_bit, toggle_plane};
