// SPDX-FileCopyrightText: 2026 The PPVM Authors
// SPDX-License-Identifier: Apache-2.0

//! Applying the Clifford `C` to a dense vector, by synthesizing `C` into
//! elementary gates from its inverse tableau.

use num_complex::Complex64;
use ppvm_pauli_kernels::heisenberg;

use super::InverseTableau;

/// An elementary gate of the synthesized circuit.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Gate {
    H(usize),
    S(usize),
    SDag(usize),
    SqrtX(usize),
    /// Only in inverted sequences (see `apply_inverse_to`).
    SqrtXDag(usize),
    Cx(usize, usize),
    Swap(usize, usize),
}

impl InverseTableau {
    /// `v ← C v` for a dense vector over all `n` qubits (bit `q` of an index is
    /// qubit `q`), up to a global phase: the tableau does not track one.
    ///
    /// The rows of `C⁻¹` are reduced to `±X_q`, `±Z_q` by conjugating them with
    /// gates `g_1 … g_m` (Aaronson–Gottesman elimination), so that
    /// `g_m ⋯ g_1 C⁻¹ = R`, a Pauli. Then `C = R g_m ⋯ g_1` up to phase:
    /// `g_1` applies first. `O(n²)` gates of `O(2ⁿ)` each.
    pub fn apply_to(&self, v: &mut [Complex64]) {
        assert_eq!(v.len(), 1usize << self.n, "vector length must be 2^n");
        let (gates, x_flips, z_flips) = self.synthesize();
        for g in gates {
            apply_gate(v, g);
        }
        for q in 0..self.n {
            let bit = 1usize << q;
            if z_flips[q] {
                v.iter_mut()
                    .enumerate()
                    .filter(|(i, _)| i & bit != 0)
                    .for_each(|(_, a)| *a = -*a);
            }
            if x_flips[q] {
                for i in (0..v.len()).filter(|i| i & bit == 0) {
                    v.swap(i, i | bit);
                }
            }
        }
    }

    /// `v ← C⁻¹ v`, up to a global phase, like [`apply_to`](Self::apply_to):
    /// `C⁻¹ = g_1† ⋯ g_m† R`, so `R` applies first and `g_1†` last.
    pub fn apply_inverse_to(&self, v: &mut [Complex64]) {
        assert_eq!(v.len(), 1usize << self.n, "vector length must be 2^n");
        let (gates, x_flips, z_flips) = self.synthesize();
        for q in 0..self.n {
            let bit = 1usize << q;
            // R = X^x Z^z on each qubit; up to phase, its inverse is Z^z X^x.
            if x_flips[q] {
                for i in (0..v.len()).filter(|i| i & bit == 0) {
                    v.swap(i, i | bit);
                }
            }
            if z_flips[q] {
                v.iter_mut()
                    .enumerate()
                    .filter(|(i, _)| i & bit != 0)
                    .for_each(|(_, a)| *a = -*a);
            }
        }
        for &g in gates.iter().rev() {
            let inverse = match g {
                Gate::S(q) => Gate::SDag(q),
                Gate::SDag(q) => Gate::S(q),
                Gate::SqrtX(q) => Gate::SqrtXDag(q),
                Gate::SqrtXDag(q) => Gate::SqrtX(q),
                g => g,
            };
            apply_gate(v, inverse);
        }
    }

    /// Gates `g_1 … g_m` with `g_m ⋯ g_1 C⁻¹ = R`, and `R = ∏ X^x Z^z` as the
    /// qubits where it has an X (`x`) and a Z (`z`) factor.
    fn synthesize(&self) -> (Vec<Gate>, Vec<bool>, Vec<bool>) {
        let n = self.n;
        let mut t = self.clone();
        let mut gates = Vec::new();
        // Conjugating every row by g is the change of basis by V = g†, whose
        // Heisenberg rule (V† P V = g P g†) is the rule of g†.
        let mut apply = |t: &mut InverseTableau, g: Gate| {
            match g {
                Gate::H(q) => t.change_basis1(q, heisenberg::h),
                Gate::S(q) => t.change_basis1(q, heisenberg::s_dag),
                Gate::SDag(q) => t.change_basis1(q, heisenberg::s),
                Gate::SqrtX(q) => t.change_basis1(q, heisenberg::sqrt_x_dag),
                Gate::SqrtXDag(_) => unreachable!("synthesis emits no SqrtXDag"),
                Gate::Cx(c, x) => t.change_basis2(c, x, heisenberg::cnot),
                Gate::Swap(a, b) => {
                    t.change_basis2(a, b, heisenberg::cnot);
                    t.change_basis2(b, a, heisenberg::cnot);
                    t.change_basis2(a, b, heisenberg::cnot);
                }
            }
            gates.push(g);
        };
        for i in 0..n {
            // ix_i ← ±X_i. Rows of earlier qubits are reduced, and ix_i commutes
            // with them, so it has no support below i.
            for j in i..n {
                let (x, z) = (t.ix(i).x_bit(j), t.ix(i).z_bit(j));
                if z && !x {
                    apply(&mut t, Gate::H(j));
                } else if z && x {
                    apply(&mut t, Gate::S(j)); // S Y S† = −X
                }
            }
            if !t.ix(i).x_bit(i) {
                let j = (i + 1..n)
                    .find(|&j| t.ix(i).x_bit(j))
                    .expect("ix_i anticommutes with iz_i, so it has an X");
                apply(&mut t, Gate::Swap(i, j));
            }
            for j in i + 1..n {
                if t.ix(i).x_bit(j) {
                    apply(&mut t, Gate::Cx(i, j)); // X_i X_j → X_i
                }
            }
            // iz_i ← ±Z_i, keeping ix_i.
            for j in i + 1..n {
                let (x, z) = (t.iz(i).x_bit(j), t.iz(i).z_bit(j));
                if x && !z {
                    apply(&mut t, Gate::H(j));
                } else if x && z {
                    apply(&mut t, Gate::SDag(j)); // S† Y S = X
                    apply(&mut t, Gate::H(j));
                }
            }
            for j in i + 1..n {
                if t.iz(i).z_bit(j) {
                    apply(&mut t, Gate::Cx(j, i)); // Z_i Z_j → Z_i, X_i kept
                }
            }
            if t.iz(i).x_bit(i) {
                apply(&mut t, Gate::SqrtX(i)); // fixes X, turns Y into ±Z
            }
        }
        // R X_q R† = −X_q where R has a Z on q, and R Z_q R† = −Z_q where it has an X.
        let z_flips = (0..n).map(|q| t.ix(q).negative).collect();
        let x_flips = (0..n).map(|q| t.iz(q).negative).collect();
        debug_assert!((0..n).all(|q| {
            (0..n).all(|j| {
                t.ix(q).x_bit(j) == (j == q)
                    && !t.ix(q).z_bit(j)
                    && !t.iz(q).x_bit(j)
                    && t.iz(q).z_bit(j) == (j == q)
            })
        }));
        (gates, x_flips, z_flips)
    }
}

fn apply_gate(v: &mut [Complex64], g: Gate) {
    let one_qubit = |v: &mut [Complex64], q: usize, m: [[Complex64; 2]; 2]| {
        let bit = 1usize << q;
        for i in (0..v.len()).filter(|i| i & bit == 0) {
            let (a, b) = (v[i], v[i | bit]);
            v[i] = m[0][0] * a + m[0][1] * b;
            v[i | bit] = m[1][0] * a + m[1][1] * b;
        }
    };
    let (o, l, i) = (
        Complex64::new(0.0, 0.0),
        Complex64::new(1.0, 0.0),
        Complex64::new(0.0, 1.0),
    );
    match g {
        Gate::H(q) => {
            let r = Complex64::new(std::f64::consts::FRAC_1_SQRT_2, 0.0);
            one_qubit(v, q, [[r, r], [r, -r]]);
        }
        Gate::S(q) => one_qubit(v, q, [[l, o], [o, i]]),
        Gate::SDag(q) => one_qubit(v, q, [[l, o], [o, -i]]),
        Gate::SqrtX(q) => {
            let (p, m) = (Complex64::new(0.5, 0.5), Complex64::new(0.5, -0.5));
            one_qubit(v, q, [[p, m], [m, p]]);
        }
        Gate::SqrtXDag(q) => {
            let (p, m) = (Complex64::new(0.5, 0.5), Complex64::new(0.5, -0.5));
            one_qubit(v, q, [[m, p], [p, m]]);
        }
        Gate::Cx(c, t) => {
            let (cb, tb) = (1usize << c, 1usize << t);
            for k in (0..v.len()).filter(|k| k & cb != 0 && k & tb == 0) {
                v.swap(k, k | tb);
            }
        }
        Gate::Swap(a, b) => {
            let (ab, bb) = (1usize << a, 1usize << b);
            for k in (0..v.len()).filter(|k| k & ab != 0 && k & bb == 0) {
                v.swap(k, (k ^ ab) | bb);
            }
        }
    }
}
