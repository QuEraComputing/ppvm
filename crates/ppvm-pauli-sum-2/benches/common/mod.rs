// SPDX-FileCopyrightText: 2026 The PPVM Authors
// SPDX-License-Identifier: Apache-2.0

//! Shared by `micro` and `circuits`. Inputs are deterministic and independent
//! of the engine, so a baseline saved on one revision measures the same input
//! on the next.

use criterion::Criterion;
use std::time::Duration;

/// The other crates' `micro` settings; slow groups override the sample count.
pub fn configure() -> Criterion {
    Criterion::default()
        .warm_up_time(Duration::from_secs(1))
        .measurement_time(Duration::from_secs(3))
        .sample_size(50)
}

/// xorshift64: deterministic, and no extra dev-dependency.
pub struct Rng(u64);

impl Rng {
    pub fn new(seed: u64) -> Self {
        Self(seed.wrapping_mul(0x9e37_79b9_7f4a_7c15) | 1)
    }

    pub fn next(&mut self) -> u64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        self.0
    }

    pub fn below(&mut self, bound: usize) -> usize {
        (self.next() % bound as u64) as usize
    }
}

/// `p` at `site`, identity elsewhere, on `n` sites.
pub fn site_word(n: usize, site: usize, p: char) -> String {
    (0..n).map(|q| if q == site { p } else { 'I' }).collect()
}
