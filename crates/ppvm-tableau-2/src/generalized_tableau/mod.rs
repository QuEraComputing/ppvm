// SPDX-FileCopyrightText: 2026 The PPVM Authors
// SPDX-License-Identifier: Apache-2.0

//! [`GeneralizedTableau`]: the simulator, `|ψ⟩ = C |χ⟩`.
//!
//! - `data`: the struct, constructors and shared helpers.
//! - `gates`: Clifford, T, rotation and `U3` gates, and reset.
//! - `measure`: Z measurement.
//! - `loss`: loss and leakage channels.
//! - `noise`: Pauli and depolarizing channels.
//! - `query`: expectation values, probabilities, postselection, state vector.
//! - `phase`: optional global phase tracking.

mod data;
mod gates;
mod loss;
mod measure;
mod noise;
mod phase;
mod query;
mod status;

pub use data::GeneralizedTableau;
pub use query::IMPOSSIBLE_PROBABILITY;
