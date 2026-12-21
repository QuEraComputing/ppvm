// SPDX-FileCopyrightText: 2026 The PPVM Authors
// SPDX-License-Identifier: Apache-2.0

//! [`GeneralizedTableau`]: the simulator, `|ψ⟩ = C |χ⟩`.
//!
//! - `data`: the struct, constructors and shared helpers.
//! - `gates`: Clifford, T, rotation and `U3` gates, and reset.
//! - `measure`: Z measurement.
//! - `project`: post-selected Z measurement.
//! - `expectation`: Pauli expectation values.
//! - `loss`: loss and leakage channels.
//! - `noise`: Pauli and depolarizing channels.

mod data;
mod expectation;
mod gates;
mod loss;
mod measure;
mod noise;
mod project;
mod status;

pub use data::GeneralizedTableau;
pub use project::ImpossibleOutcome;
pub use status::QubitStatus;
