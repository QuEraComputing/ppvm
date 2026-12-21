// SPDX-FileCopyrightText: 2026 The PPVM Authors
// SPDX-License-Identifier: Apache-2.0

//! [`VirtualView`]: the part of the tableau a virtual state may use.

use ppvm_pauli_kernels::row_product;
use ppvm_traits_2::Pauli;

use super::bitword::{BITWORD_BITS, BitWord, ZERO, bit_position, get_bit, mask_if};
use super::{InverseTableau, RowRef};

/// A set of qubits as packed bits, e.g. the active virtual qubits, so rows
/// can be classified against it word by word.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct QubitMask {
    pub(super) words: Vec<BitWord>,
}

impl QubitMask {
    /// The empty set over `n` qubits.
    pub fn new(n: usize) -> Self {
        Self {
            words: vec![ZERO; n.div_ceil(BITWORD_BITS)],
        }
    }

    pub fn contains(&self, q: usize) -> bool {
        get_bit(&self.words, q)
    }

    pub fn set(&mut self, q: usize, member: bool) {
        let (w, m) = bit_position(q);
        self.words[w] = self.words[w] & !m | m & mask_if(member);
    }
}

/// An owned row, e.g. a product of rows: its X words, Z words and sign.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct OwnedRow {
    x: Vec<BitWord>,
    z: Vec<BitWord>,
    negative: bool,
}

impl OwnedRow {
    pub fn row(&self) -> RowRef<'_> {
        RowRef {
            x: &self.x,
            z: &self.z,
            negative: self.negative,
        }
    }
}

/// The virtual side of an [`InverseTableau`]: row reads and changes of basis
/// `C ← C·V`, but no physical gates. A virtual state gets this view, so it can
/// change basis together with its own state while `|ψ⟩` stays the same.
pub struct VirtualView<'a> {
    t: &'a mut InverseTableau,
}

impl InverseTableau {
    pub fn virtual_view(&mut self) -> VirtualView<'_> {
        VirtualView { t: self }
    }

    /// `O = C⁻¹ P C` for `P = ⊗ P_q` given as `(q, P_q)` on distinct qubits.
    /// `P` is Hermitian, so `O` is a Pauli string with sign ±1.
    #[inline]
    pub fn pauli_product(&self, paulis: impl IntoIterator<Item = (usize, Pauli)>) -> OwnedRow {
        let stride = self.stride;
        let (mut x, mut z) = (vec![ZERO; stride], vec![ZERO; stride]);
        // Power of `i` in front of the product of the bare rows.
        let mut phase = 0u8;
        for (q, p) in paulis {
            let [has_x, has_z] = p.xz_bits();
            // `row_product` gives the power of `i` from the product; a row's sign adds `i²`.
            if has_x {
                let r = self.ix(q);
                let times_row = row_product(&mut x, &mut z, r.x, r.z) + 2 * u8::from(r.negative);
                phase = phase.wrapping_add(times_row);
            }
            if has_z {
                let r = self.iz(q);
                let times_row = row_product(&mut x, &mut z, r.x, r.z) + 2 * u8::from(r.negative);
                phase = phase.wrapping_add(times_row);
            }
            // `Y = i·X·Z`, so `C⁻¹ Y_q C = i · ix_q · iz_q`.
            phase = phase.wrapping_add(u8::from(has_x && has_z));
        }
        debug_assert_eq!(phase % 2, 0, "conjugate of a Hermitian Pauli is Hermitian");
        OwnedRow {
            x,
            z,
            negative: phase % 4 == 2,
        }
    }
}

impl VirtualView<'_> {
    pub fn num_qubits(&self) -> usize {
        self.t.num_qubits()
    }

    /// Row `ix_q = C⁻¹ X_q C`.
    pub fn ix(&self, q: usize) -> RowRef<'_> {
        self.t.ix(q)
    }

    /// Row `iz_q = C⁻¹ Z_q C`.
    pub fn iz(&self, q: usize) -> RowRef<'_> {
        self.t.iz(q)
    }

    /// `O = C⁻¹ (∏ Z_q) C = ∏ iz_q` over `qubits`, which must be distinct.
    pub fn iz_product(&self, qubits: &[usize]) -> OwnedRow {
        self.pauli_product(qubits.iter().map(|&q| (q, Pauli::Z)))
    }

    /// See [`InverseTableau::pauli_product`].
    #[inline]
    pub fn pauli_product(&self, paulis: impl IntoIterator<Item = (usize, Pauli)>) -> OwnedRow {
        self.t.pauli_product(paulis)
    }

    /// See [`InverseTableau::change_basis1`].
    pub fn change_basis1(&mut self, v: usize, rule: impl Fn(bool, bool) -> ([bool; 2], bool)) {
        self.t.change_basis1(v, rule);
    }

    /// See [`InverseTableau::change_basis2`].
    pub fn change_basis2(
        &mut self,
        a: usize,
        b: usize,
        rule: impl Fn([bool; 4]) -> ([bool; 4], bool),
    ) {
        self.t.change_basis2(a, b, rule);
    }

    /// See [`InverseTableau::fan_out`].
    pub fn fan_out(
        &mut self,
        pivot: usize,
        cx_targets: &[usize],
        cz_targets: &[usize],
        last: impl Fn(bool, bool) -> ([bool; 2], bool),
    ) {
        self.t.fan_out(pivot, cx_targets, cz_targets, last);
    }

    /// Measure `Z_q` with every virtual qubit dormant, i.e. on `C |0…0⟩`. See
    /// [`InverseTableau::measure`]; the collapse is a change of basis only.
    pub fn measure(&mut self, q: usize, coin: impl FnOnce() -> bool) -> bool {
        self.t.measure(q, coin)
    }

    /// See [`InverseTableau::collapse_dormant`].
    pub fn collapse_dormant(&mut self, q: usize, active: &QubitMask, m: bool) {
        self.t.collapse_dormant(q, active, m);
    }
}

#[cfg(test)]
mod tests {
    use ppvm_pauli_word_2::PauliWord;
    use ppvm_traits_2::PauliBits;

    use super::super::test_support::*;
    use super::*;

    /// `C⁻¹ P C` for random Pauli strings `P`, Y included, must match Heisenberg
    /// propagation of `P` as a whole word.
    #[test]
    fn pauli_product_matches_heisenberg_propagation() {
        for (i, n) in SIZES.into_iter().enumerate() {
            let circuit = random_circuit(n, 200, 0x51ed + i as u64);
            let mut t = InverseTableau::new(n);
            for &gate in &circuit {
                apply(&mut t, gate);
            }
            let mut next = xorshift(0xc0ffee + i as u64);
            for _ in 0..8 {
                let paulis: Vec<(usize, Pauli)> = (0..n)
                    .map(|q| (q, [Pauli::I, Pauli::X, Pauli::Y, Pauli::Z][next() % 4]))
                    .collect();
                let mut word = PauliWord::new(n);
                for &(q, p) in &paulis {
                    let [x, z] = p.xz_bits();
                    word.set_x_bit(q, x);
                    word.set_z_bit(q, z);
                }
                let o = t.virtual_view().pauli_product(paulis);
                assert_row_eq(o.row(), &heisenberg(word, &circuit), n);
            }
        }
    }
}
