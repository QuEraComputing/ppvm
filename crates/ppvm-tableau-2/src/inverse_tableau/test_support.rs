// SPDX-FileCopyrightText: 2026 The PPVM Authors
// SPDX-License-Identifier: Apache-2.0

//! Helpers shared by the tableau's unit tests.

use ppvm_pauli_kernels::Bits;
use ppvm_pauli_word_2::PauliWord;
use ppvm_phased_pauli_word_2::Phased;
use ppvm_traits_2::{Clifford, PauliBits, Phase};

use super::{InverseTableau, RowRef};

pub(super) const SIZES: [usize; 7] = [1, 2, 7, 63, 64, 65, 130];

/// Whether two rows anticommute: odd symplectic product.
fn anticommute(a: RowRef, b: RowRef) -> bool {
    let mut parity = 0;
    for i in 0..a.x.len() {
        parity ^= ((a.x[i] & b.z[i]) ^ (a.z[i] & b.x[i])).popcount() & 1;
    }
    parity == 1
}

/// Conjugation preserves commutation: `ix_a`, `iz_b` anticommute iff `a == b`.
pub(super) fn assert_canonical_commutation(t: &InverseTableau) {
    let n = t.num_qubits();
    for a in 0..n {
        for b in 0..n {
            assert_eq!(anticommute(t.ix(a), t.iz(b)), a == b);
            assert!(!anticommute(t.ix(a), t.ix(b)));
            assert!(!anticommute(t.iz(a), t.iz(b)));
        }
    }
}

#[derive(Clone, Copy, Debug)]
pub(super) enum Gate {
    One(usize, usize),
    Two(usize, usize, usize),
}

/// `gate` as a physical gate (or on any `Clifford`).
pub(super) fn apply<T: Clifford>(t: &mut T, gate: Gate) {
    match gate {
        Gate::One(g, q) => match g {
            0 => t.x(q),
            1 => t.y(q),
            2 => t.z(q),
            3 => t.h(q),
            4 => t.s(q),
            5 => t.s_dag(q),
            6 => t.sqrt_x(q),
            7 => t.sqrt_x_dag(q),
            8 => t.sqrt_y(q),
            _ => t.sqrt_y_dag(q),
        },
        Gate::Two(g, a, b) => match g {
            0 => t.cnot(a, b),
            1 => t.cz(a, b),
            _ => t.cy(a, b),
        },
    }
}

type Rule1 = fn(bool, bool) -> ([bool; 2], bool);
type Rule2 = fn([bool; 4]) -> ([bool; 4], bool);

/// `gate` as a change of basis on virtual qubits, `C ← C·V`.
pub(super) fn change_basis(t: &mut InverseTableau, gate: Gate) {
    use ppvm_pauli_kernels::heisenberg as rules;
    let one: [Rule1; 10] = [
        rules::x,
        rules::y,
        rules::z,
        rules::h,
        rules::s,
        rules::s_dag,
        rules::sqrt_x,
        rules::sqrt_x_dag,
        rules::sqrt_y,
        rules::sqrt_y_dag,
    ];
    let two: [Rule2; 3] = [rules::cnot, rules::cz, rules::cy];
    match gate {
        Gate::One(g, v) => t.change_basis1(v, one[g]),
        Gate::Two(g, a, b) => t.change_basis2(a, b, two[g]),
    }
}

/// A xorshift stream from `seed`.
pub(super) fn xorshift(mut seed: u64) -> impl FnMut() -> usize {
    move || {
        seed ^= seed << 13;
        seed ^= seed >> 7;
        seed ^= seed << 17;
        seed as usize
    }
}

/// A random circuit from a xorshift seed.
pub(super) fn random_circuit(n: usize, len: usize, seed: u64) -> Vec<Gate> {
    let mut next = xorshift(seed);
    (0..len)
        .map(|_| {
            if n < 2 || next().is_multiple_of(3) {
                Gate::One(next() % 10, next() % n)
            } else {
                let a = next() % n;
                let b = (a + 1 + next() % (n - 1)) % n;
                Gate::Two(next() % 3, a, b)
            }
        })
        .collect()
}

pub(super) type Reference = Phased<PauliWord<[u64; 4]>>;

/// `C⁻¹ P C` for `C = G_m ⋯ G_1`: propagate `P` through the gates in reverse.
pub(super) fn heisenberg(word: PauliWord<[u64; 4]>, circuit: &[Gate]) -> Reference {
    let mut p = Phased::new(word);
    for &gate in circuit.iter().rev() {
        apply(&mut p, gate);
    }
    p
}

pub(super) fn assert_row_eq(row: RowRef, expected: &Reference, n: usize) {
    for j in 0..n {
        assert_eq!(row.x_bit(j), expected.word().x_bit(j), "x bit {j}");
        assert_eq!(row.z_bit(j), expected.word().z_bit(j), "z bit {j}");
    }
    let negative = match expected.phase() {
        Phase::Pos1 => false,
        Phase::Neg1 => true,
        phase => panic!("non-Hermitian reference phase {phase:?}"),
    };
    assert_eq!(row.negative, negative, "sign");
}
