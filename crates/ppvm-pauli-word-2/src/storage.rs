// SPDX-FileCopyrightText: 2026 The PPVM Authors
// SPDX-License-Identifier: Apache-2.0

#[cfg(target_endian = "big")]
use bitvec::array::BitArray;
use bitvec::view::{BitView, BitViewSized};
use num::PrimInt;
use ppvm_pauli_kernels::Bits;
use std::hash::Hash;

/// Default storage is `u64`, or `usize` on wasm32 where `bitvec` lacks `u64` support.
#[cfg(not(target_arch = "wasm32"))]
pub type DefaultStorage = u64;

/// wasm32 default storage; `bitvec` requires a supported native integer type.
#[cfg(target_arch = "wasm32")]
pub type DefaultStorage = usize;

/// Fixed-size storage for one Pauli bit plane: `u64`, `[u8; N]`, or `[u64; N]`.
/// `Pod` permits safe byte views for hashing; `PrimInt` and `Bits` enable whole-integer kernels.
pub trait PauliStorage:
    BitViewSized
    + BitView<Store: PrimInt + Bits>
    + Copy
    + Hash
    + Eq
    + Send
    + Sync
    + std::fmt::Debug
    + bytemuck::Pod
{
}

impl<A> PauliStorage for A where
    A: BitViewSized
        + BitView<Store: PrimInt + Bits>
        + Copy
        + Hash
        + Eq
        + Send
        + Sync
        + std::fmt::Debug
        + bytemuck::Pod
{
}

/// Flips one selected bit directly, without constructing or hashing a word.
#[inline(always)]
pub fn toggle_plane<A: PauliStorage>(plane: &mut A, qubit: usize, toggle: bool) {
    if !toggle {
        return;
    }
    #[cfg(target_endian = "little")]
    {
        bytemuck::bytes_of_mut(plane)[qubit >> 3] ^= 1 << (qubit & 7);
    }
    #[cfg(target_endian = "big")]
    {
        let mut bits = BitArray::new(*plane);
        let value = bits[qubit];
        bits.set(qubit, !value);
        *plane = bits.data;
    }
}

/// Read a single packed bit in bitvec order.
#[inline(always)]
pub fn plane_bit<A: PauliStorage>(plane: &A, qubit: usize) -> bool {
    #[cfg(target_endian = "little")]
    {
        let bytes = bytemuck::bytes_of(plane);
        bytes[qubit >> 3] & (1 << (qubit & 7)) != 0
    }
    #[cfg(target_endian = "big")]
    {
        BitArray::<A>::new(*plane)[qubit]
    }
}
