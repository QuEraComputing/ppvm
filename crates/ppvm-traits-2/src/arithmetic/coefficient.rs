// SPDX-FileCopyrightText: 2026 The PPVM Authors
// SPDX-License-Identifier: Apache-2.0

use std::ops::{Add, AddAssign, Mul, MulAssign, Neg, Sub};

pub trait Coefficient:
    PartialEq
    + Clone
    + num::Zero
    + num::One
    + Neg<Output = Self>
    + Add<Self, Output = Self>
    + Sub<Self, Output = Self>
    + Mul<Self, Output = Self>
    + AddAssign<Self>
    + for<'a> AddAssign<&'a Self>
    + MulAssign<Self>
    + for<'a> MulAssign<&'a Self>
    + std::iter::Sum
    + Send
    + Sync
{
    /// Move coefficients during bijective rekeys, avoiding potentially expensive clones.
    /// Small numeric types may opt into a faster borrowed traversal instead.
    const PREFER_MOVED_REKEY: bool = true;

    /// Multiply by `sign ∈ {-1, +1}` (encoded as `i8`).
    fn mul_sign(&self, sign: i8) -> Self;

    /// Multiply this coefficient in place by `sign ∈ {-1, +1}`.
    #[inline]
    fn mul_sign_assign(&mut self, sign: i8) {
        *self = self.mul_sign(sign)
    }

    /// Nonnegative magnitude. Exposes a property of the value for a `Policy` to
    /// threshold; it does not itself decide any cutoff. Replaces the old
    /// `Coefficient::cutoff`.
    fn magnitude(&self) -> f64;
}

impl Coefficient for f64 {
    const PREFER_MOVED_REKEY: bool = false;

    #[inline]
    fn mul_sign(&self, sign: i8) -> Self {
        (sign as f64) * (*self)
    }

    #[inline]
    fn magnitude(&self) -> f64 {
        self.abs()
    }
}

impl Coefficient for num::Complex<f64> {
    const PREFER_MOVED_REKEY: bool = false;

    #[inline]
    fn mul_sign(&self, sign: i8) -> Self {
        (sign as f64) * (*self)
    }

    #[inline]
    fn magnitude(&self) -> f64 {
        self.norm()
    }
}
