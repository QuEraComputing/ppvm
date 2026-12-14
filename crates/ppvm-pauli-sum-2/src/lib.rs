// SPDX-FileCopyrightText: 2026 The PPVM Authors
// SPDX-License-Identifier: Apache-2.0

mod clifford;
mod compare;
mod damping;
mod display;
mod loss;
mod noise;
mod ops;
mod pattern;
mod policy;
mod producer;
mod product;
mod projection;
mod readout;
mod rotation;
mod store;
mod sum;

pub use pattern::{EnumMatchesPauliPattern, PatternParseError, PatternSite, PauliPattern};
pub use policy::{
    CoefficientThreshold, CombinedPolicy, MaxLossWeight, MaxPauliWeight, NoPolicy, Policy,
};
pub use producer::RekeyProducer;
pub use readout::{Pattern, SiteSet};
pub use store::{
    ApplyProducer, BranchInPlace, HashMapStore, MultiplyInPlace, RekeyBijective, SignFlipByKey,
    StoreAlloc, UpdateCoefficients,
};
pub use sum::{PreserveSet, Sum};

pub use ppvm_lossy_pauli_word_2::LossyPauliWord;
pub use ppvm_pauli_word_2::PauliWord;

/// A Pauli sum backed by a hash map, with real coefficients by default.
pub type PauliSum<C = f64, P = NoPolicy> = Sum<HashMapStore<PauliWord, C>, P>;

/// A Pauli sum whose words can represent lost qubits.
pub type LossyPauliSum<C = f64, P = NoPolicy> = Sum<HashMapStore<LossyPauliWord, C>, P>;
