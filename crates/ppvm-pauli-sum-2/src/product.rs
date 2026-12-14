// SPDX-FileCopyrightText: 2026 The PPVM Authors
// SPDX-License-Identifier: Apache-2.0

//! Distributive products: `(Σ a_p P)(Σ b_q Q) = Σ a_p b_q i^k (PQ)`, where the word
//! product's residual phase `i^k` is absorbed into the coefficient. This needs a
//! coefficient ring with an imaginary unit, so real-coefficient sums and lossy
//! words have no product. Exact zeros stay stored; reduction and truncation are
//! explicit. Products retain the destination's policy and preserved keys.

use std::ops::{Mul, MulAssign};

use ppvm_pauli_word_2::{PauliStorage, PauliWord};
use ppvm_traits_2::{ImaginaryUnit, KeyProduct, Multiply, Word};

use crate::{MultiplyInPlace, RekeyBijective, StoreAlloc, Sum};

impl<S, P> Sum<S, P>
where
    S: Multiply,
    S::Key: KeyProduct,
    S::Coeff: ImaginaryUnit,
{
    /// Accumulate `self * rhs` into `acc`, retaining its policy and preserved keys.
    /// Exact zeros remain stored; no reduction or truncation is performed.
    /// Panics before mutation unless all three widths agree.
    pub fn multiply_into<P2, P3>(&self, rhs: &Sum<S, P2>, acc: &mut Sum<S, P3>) {
        assert_eq!(
            self.n_sites(),
            rhs.n_sites(),
            "product requires equal widths"
        );
        assert_eq!(
            self.n_sites(),
            acc.n_sites(),
            "product requires equal widths"
        );
        self.storage.multiply_into(&rhs.storage, &mut acc.storage);
    }
}

impl<S, P> Sum<S, P>
where
    S: MultiplyInPlace,
    S::Key: KeyProduct,
    S::Coeff: ImaginaryUnit,
{
    /// Replace `self` with `self * rhs`, retaining its policy and preserved keys.
    /// Reuses auxiliary storage when supported by the backend.
    /// Exact zeros remain stored; no reduction or truncation is performed.
    /// Panics before mutation if widths differ.
    pub fn multiply_in_place<P2>(&mut self, rhs: &Sum<S, P2>) {
        assert_eq!(
            self.n_sites(),
            rhs.n_sites(),
            "product requires equal widths"
        );
        self.storage.multiply_in_place(&rhs.storage);
    }
}

impl<S, P, P2> MulAssign<&Sum<S, P2>> for Sum<S, P>
where
    S: MultiplyInPlace,
    S::Key: KeyProduct,
    S::Coeff: ImaginaryUnit,
{
    fn mul_assign(&mut self, rhs: &Sum<S, P2>) {
        self.multiply_in_place(rhs);
    }
}

impl<S, P, P2> MulAssign<Sum<S, P2>> for Sum<S, P>
where
    S: MultiplyInPlace,
    S::Key: KeyProduct,
    S::Coeff: ImaginaryUnit,
{
    fn mul_assign(&mut self, rhs: Sum<S, P2>) {
        self.multiply_in_place(&rhs);
    }
}

impl<A: PauliStorage, H, S, P> Sum<S, P>
where
    S: RekeyBijective<Key = PauliWord<A, H>>,
    PauliWord<A, H>: KeyProduct + Word,
    S::Coeff: ImaginaryUnit,
{
    /// Right-multiply every term by `rhs`, absorbing its Pauli phase into the coefficient.
    /// Uses one bijective rekey pass, reusing auxiliary storage when available.
    /// Zero coefficients, policy, and preserved keys remain intact; no reduction
    /// or truncation is performed. Panics before mutation if widths differ.
    /// Requires coefficients that can represent imaginary phases.
    pub fn mul_word_assign(&mut self, rhs: &PauliWord<A, H>) {
        assert_eq!(
            self.n_sites(),
            rhs.n_sites(),
            "product requires equal widths"
        );
        // XOR with a fixed Pauli word is injective. A general KeyProduct need
        // not be, so this fast path is restricted to ordinary Pauli words.
        self.storage.rekey_bijective(|key, coeff| {
            let (product, phase) = key.key_mul(rhs);
            *coeff = phase.apply(coeff);
            Some(product)
        });
    }
}

impl<A: PauliStorage, H, S, P> MulAssign<&PauliWord<A, H>> for Sum<S, P>
where
    S: RekeyBijective<Key = PauliWord<A, H>>,
    PauliWord<A, H>: KeyProduct + Word,
    S::Coeff: ImaginaryUnit,
{
    fn mul_assign(&mut self, rhs: &PauliWord<A, H>) {
        self.mul_word_assign(rhs);
    }
}

/// Real coefficients cannot represent the imaginary phases:
/// ```compile_fail
/// use ppvm_pauli_sum_2::{PauliSum, PauliWord};
/// PauliSum::<f64>::new(1).mul_word_assign(&PauliWord::from("Y"));
/// ```
impl<A: PauliStorage, H, S, P> MulAssign<PauliWord<A, H>> for Sum<S, P>
where
    S: RekeyBijective<Key = PauliWord<A, H>>,
    PauliWord<A, H>: KeyProduct + Word,
    S::Coeff: ImaginaryUnit,
{
    fn mul_assign(&mut self, rhs: PauliWord<A, H>) {
        self.mul_word_assign(&rhs);
    }
}

impl<A: PauliStorage, H, S, P> Mul<&PauliWord<A, H>> for Sum<S, P>
where
    S: RekeyBijective<Key = PauliWord<A, H>>,
    PauliWord<A, H>: KeyProduct + Word,
    S::Coeff: ImaginaryUnit,
{
    type Output = Self;

    fn mul(mut self, rhs: &PauliWord<A, H>) -> Self {
        self.mul_word_assign(rhs);
        self
    }
}

impl<A: PauliStorage, H, S, P> Mul<PauliWord<A, H>> for Sum<S, P>
where
    S: RekeyBijective<Key = PauliWord<A, H>>,
    PauliWord<A, H>: KeyProduct + Word,
    S::Coeff: ImaginaryUnit,
{
    type Output = Self;

    fn mul(self, rhs: PauliWord<A, H>) -> Self {
        self.mul(&rhs)
    }
}

/// Multiplies every pair of terms, so this costs `|self| · |rhs|` word products.
/// Order matters, since Pauli words need not commute. Policies may differ; the
/// result keeps the left one. Panics if the widths differ.
impl<S, P, P2> Mul<&Sum<S, P2>> for &Sum<S, P>
where
    S: Multiply + StoreAlloc,
    S::Key: KeyProduct,
    S::Coeff: ImaginaryUnit,
    P: Clone,
{
    type Output = Sum<S, P>;

    fn mul(self, rhs: &Sum<S, P2>) -> Self::Output {
        assert_eq!(
            self.n_sites(),
            rhs.n_sites(),
            "product requires equal widths"
        );
        if self.is_empty() || rhs.is_empty() {
            return self.empty_like(0);
        }
        let mut out = self.empty_like(self.len().max(rhs.len()));
        self.storage.multiply_into(&rhs.storage, &mut out.storage);
        out
    }
}

// Owned operands forward to the borrowed product, which always builds a fresh
// store, so taking ownership saves nothing but lets `a * b` read naturally.
impl<S, P, P2> Mul<Sum<S, P2>> for Sum<S, P>
where
    S: Multiply + StoreAlloc,
    S::Key: KeyProduct,
    S::Coeff: ImaginaryUnit,
    P: Clone,
{
    type Output = Sum<S, P>;

    fn mul(self, rhs: Sum<S, P2>) -> Self::Output {
        &self * &rhs
    }
}

impl<S, P, P2> Mul<&Sum<S, P2>> for Sum<S, P>
where
    S: Multiply + StoreAlloc,
    S::Key: KeyProduct,
    S::Coeff: ImaginaryUnit,
    P: Clone,
{
    type Output = Sum<S, P>;

    fn mul(self, rhs: &Sum<S, P2>) -> Self::Output {
        &self * rhs
    }
}

impl<S, P, P2> Mul<Sum<S, P2>> for &Sum<S, P>
where
    S: Multiply + StoreAlloc,
    S::Key: KeyProduct,
    S::Coeff: ImaginaryUnit,
    P: Clone,
{
    type Output = Sum<S, P>;

    fn mul(self, rhs: Sum<S, P2>) -> Self::Output {
        self * &rhs
    }
}
