// SPDX-FileCopyrightText: 2026 The PPVM Authors
// SPDX-License-Identifier: Apache-2.0

//! Statistics of a few physical qubits `D` of `|ψ⟩ = C |χ⟩` with
//! `|χ⟩ = |φ⟩ ⊗ |0…0⟩`, at a cost set by `|D|` and the active qubits rather
//! than by the number of qubits: Z-basis probabilities, the reduced density
//! matrix, and the largest conditional ket (the amplitude display of Quirk).
//!
//! **Reduction.** A Pauli `P` on `D` has `⟨ψ|P|ψ⟩ = ⟨χ|C⁻¹PC|χ⟩`. The
//! conjugated generators of the Paulis wanted (e.g. `X_d`, `Z_d` for `d ∈ D`)
//! are row-reduced so that:
//!
//! - products with an X on a dormant qubit have expectation 0 (*random*);
//! - products acting as `±1` on `χ` have expectation `±1` (*stabilizers*);
//! - the rest generate a group whose restriction to the active axes is put in
//!   symplectic normal form: *pairs* `(A_i, B_i)` and *isotropic* `E_j`. A
//!   Clifford `T` on the axes maps them to `X_i`, `Z_i` and `Z_{g+j}`, so their
//!   expectations are those of single-axis Paulis in `φ' = T φ`.
//!
//! Every statistic then follows from `φ'` and the physical side of the
//! generators, with work `O(2^k)` per pass over `φ'` plus `O(2^|D|)`-sized
//! transforms.

use std::collections::VecDeque;

use num_complex::Complex64;

use super::GeneralizedTableau;
use crate::{ActiveDormant, DenseState, InverseTableau, RowRef};

/// A Pauli operator `i^phase · X^x · Z^z` on `len` qubits.
#[derive(Clone, Debug, PartialEq, Eq)]
struct Op {
    x: Vec<u64>,
    z: Vec<u64>,
    phase: u8,
}

fn bit(words: &[u64], q: usize) -> bool {
    (words[q / 64] >> (q % 64)) & 1 == 1
}

fn set(words: &mut [u64], q: usize) {
    words[q / 64] |= 1 << (q % 64);
}

impl Op {
    fn identity(len: usize) -> Self {
        let w = len.div_ceil(64).max(1);
        Self {
            x: vec![0; w],
            z: vec![0; w],
            phase: 0,
        }
    }

    fn single_x(len: usize, q: usize) -> Self {
        let mut o = Self::identity(len);
        set(&mut o.x, q);
        o
    }

    fn single_z(len: usize, q: usize) -> Self {
        let mut o = Self::identity(len);
        set(&mut o.z, q);
        o
    }

    /// A tableau row (a Hermitian Pauli string with a sign) on `len` qubits.
    fn from_row(row: RowRef<'_>, len: usize) -> Self {
        let mut o = Self::identity(len);
        for q in 0..len {
            if row.x_bit(q) {
                set(&mut o.x, q);
            }
            if row.z_bit(q) {
                set(&mut o.z, q);
            }
        }
        // Y = i·X·Z, so the string is i^{#Y} X^x Z^z.
        o.phase = ((o.xz_weight() + 2 * u32::from(row.negative)) % 4) as u8;
        o
    }

    fn xz_weight(&self) -> u32 {
        self.x
            .iter()
            .zip(&self.z)
            .map(|(a, b)| (a & b).count_ones())
            .sum()
    }

    /// `self ← self · o`.
    fn mul(&mut self, o: &Op) {
        // X^a Z^b X^c Z^d = (−1)^{b·c} X^{a+c} Z^{b+d}.
        let bc: u32 = self
            .z
            .iter()
            .zip(&o.x)
            .map(|(b, c)| (b & c).count_ones())
            .sum();
        self.phase = ((u32::from(self.phase) + u32::from(o.phase) + 2 * bc) % 4) as u8;
        for (a, c) in self.x.iter_mut().zip(&o.x) {
            *a ^= c;
        }
        for (b, d) in self.z.iter_mut().zip(&o.z) {
            *b ^= d;
        }
    }

    fn anticommutes(&self, o: &Op) -> bool {
        let s: u32 = self
            .x
            .iter()
            .zip(&o.z)
            .chain(self.z.iter().zip(&o.x))
            .map(|(a, b)| (a & b).count_ones())
            .sum();
        s % 2 == 1
    }

    fn is_hermitian(&self) -> bool {
        (u32::from(self.phase) + self.xz_weight()).is_multiple_of(2)
    }

    /// For a Hermitian operator: whether it is `−` a Pauli string.
    fn negative(&self) -> bool {
        (u32::from(self.phase) + 4 - self.xz_weight() % 4) % 4 == 2
    }

    fn is_scalar(&self) -> bool {
        self.x.iter().chain(&self.z).all(|&w| w == 0)
    }

    /// The operator on the qubits `axes` (in that order), dropping the others.
    fn restrict(&self, axes: &[usize]) -> Op {
        let mut o = Op::identity(axes.len());
        for (j, &q) in axes.iter().enumerate() {
            if bit(&self.x, q) {
                set(&mut o.x, j);
            }
            if bit(&self.z, q) {
                set(&mut o.z, j);
            }
        }
        o.phase = self.phase;
        o
    }

    /// The low `len` bits of the X and Z parts as integers (`len ≤ 64`).
    fn low_bits(&self) -> (usize, usize) {
        (self.x[0] as usize, self.z[0] as usize)
    }

    fn row(&self, len: usize) -> (Vec<bool>, Vec<bool>, bool) {
        debug_assert!(self.is_hermitian());
        (
            (0..len).map(|q| bit(&self.x, q)).collect(),
            (0..len).map(|q| bit(&self.z, q)).collect(),
            self.negative(),
        )
    }
}

/// Something with a Pauli operator to row-reduce: a bare [`Op`], or a
/// [`Tracked`] pair. Products are kept Hermitian (scaled by `i` if needed).
trait Sym: Clone {
    fn op(&self) -> &Op;
    fn times(&mut self, o: &Self);
    fn anti(&self, o: &Self) -> bool {
        self.op().anticommutes(o.op())
    }
}

impl Sym for Op {
    fn op(&self) -> &Op {
        self
    }
    fn times(&mut self, o: &Self) {
        self.mul(o);
        if !self.is_hermitian() {
            self.phase = (self.phase + 1) % 4;
        }
    }
}

/// An operator `d` on the physical qubits of interest and its image `v`
/// (`v = C⁻¹ d C` on the virtual qubits, or later a canonical Pauli on the
/// axes of `φ'`), multiplied in lockstep so the relation stays exact.
#[derive(Clone, Debug)]
struct Tracked {
    d: Op,
    v: Op,
}

impl Sym for Tracked {
    fn op(&self) -> &Op {
        &self.v
    }
    fn times(&mut self, o: &Self) {
        self.d.mul(&o.d);
        self.v.mul(&o.v);
        if !self.v.is_hermitian() {
            self.d.phase = (self.d.phase + 1) % 4;
            self.v.phase = (self.v.phase + 1) % 4;
        }
        debug_assert!(self.d.is_hermitian());
    }
}

/// `w` made to commute with both members of the pair `(x, z)` (which
/// anticommute with each other), by multiplying in `z` and `x`.
fn orthogonalize<T: Sym>(w: &mut T, x: &T, z: &T) {
    let (a, b) = (w.anti(x), w.anti(z));
    if a {
        w.times(z);
    }
    if b {
        w.times(x);
    }
}

/// Symplectic Gram–Schmidt: pairs `(x_i, z_i)` and isotropic elements, which
/// commute with everything else, spanning the same group as `items`.
fn normal_form<T: Sym>(items: Vec<T>) -> (Vec<(T, T)>, Vec<T>) {
    let mut list: VecDeque<T> = items.into();
    let (mut pairs, mut iso) = (Vec::new(), Vec::new());
    while let Some(u) = list.pop_front() {
        if u.op().is_scalar() {
            continue;
        }
        match list.iter().position(|w| w.anti(&u)) {
            Some(i) => {
                let v = list.remove(i).expect("index from position");
                for w in list.iter_mut() {
                    orthogonalize(w, &u, &v);
                }
                pairs.push((u, v));
            }
            None => iso.push(u),
        }
    }
    (pairs, iso)
}

/// Completes `pairs` and the isotropic `iso` (all commuting with the pairs)
/// to a symplectic basis of the `len`-qubit Paulis: returns `(x_a, z_a)` per
/// axis, first the given pairs, then `(partner, iso_j)` in order, then new
/// pairs. `make` turns a single-qubit Pauli into a `T`.
fn complete<T: Sym>(
    len: usize,
    pairs: Vec<(T, T)>,
    iso: &[T],
    make: impl Fn(Op) -> T,
) -> Vec<(T, T)> {
    let mut done = pairs;
    let mut cands: Vec<T> = (0..len)
        .flat_map(|q| [Op::single_x(len, q), Op::single_z(len, q)])
        .map(make)
        .collect();
    for c in cands.iter_mut() {
        for (x, z) in &done {
            orthogonalize(c, x, z);
        }
    }
    // Partners: products of candidates anticommuting with exactly one iso
    // element each (Gaussian elimination on which ones they anticommute with).
    let c = iso.len();
    let mut partners: Vec<T> = Vec::with_capacity(c);
    {
        let syndrome = |t: &T| -> Vec<bool> { iso.iter().map(|e| t.anti(e)).collect() };
        let mut rows: Vec<(T, Vec<bool>)> =
            cands.iter().map(|t| (t.clone(), syndrome(t))).collect();
        let mut chosen: Vec<Option<(T, Vec<bool>)>> = vec![None; c];
        for j in 0..c {
            let i = rows
                .iter()
                .position(|(_, s)| s[j])
                .expect("the isotropic elements are independent");
            let (pt, ps) = rows.swap_remove(i);
            for (t, s) in rows.iter_mut().chain(chosen.iter_mut().flatten()) {
                if s[j] {
                    t.times(&pt);
                    for (a, b) in s.iter_mut().zip(&ps) {
                        *a ^= b;
                    }
                }
            }
            chosen[j] = Some((pt, ps));
        }
        for (j, entry) in chosen.into_iter().enumerate() {
            let (t, s) = entry.expect("set above");
            debug_assert!(s.iter().enumerate().all(|(l, &b)| b == (l == j)));
            partners.push(t);
        }
        // Make the partners commute with each other: multiplying F_l by E_j
        // flips only its commutation with F_j.
        for l in 0..c {
            for j in 0..l {
                if partners[l].anti(&partners[j]) {
                    let e = iso[j].clone();
                    partners[l].times(&e);
                }
            }
        }
    }
    for (f, e) in partners.into_iter().zip(iso.iter().cloned()) {
        for cand in cands.iter_mut() {
            orthogonalize(cand, &f, &e);
        }
        done.push((f, e));
    }
    let (rest, leftover) = normal_form(cands);
    debug_assert!(leftover.iter().all(|t| t.op().is_scalar()));
    done.extend(rest);
    assert_eq!(done.len(), len, "a symplectic basis has one pair per qubit");
    done
}

/// The structure of the expectations of a group of Paulis (see the module
/// docs). Physical operators are on the qubits the generators were given on.
struct Reduction {
    /// Physical operators with expectation `+1` (signs folded in).
    stabilizers: Vec<Op>,
    /// Physical `(a, b)` whose expectations are those of `X_i`, `Z_i` in `φ'`.
    pairs: Vec<(Op, Op)>,
    /// Physical `e` whose expectation is that of `Z_{g+j}` in `φ'`.
    iso: Vec<Op>,
    /// How many generators have an X on a dormant qubit (independent coins).
    random: usize,
    /// `φ' = T φ`, normalized; its axes are `[pairs | iso | others]`.
    phi: Vec<Complex64>,
    k: usize,
    /// Number of physical qubits the operators are on.
    phys: usize,
}

impl Reduction {
    fn g(&self) -> usize {
        self.pairs.len()
    }
    fn c(&self) -> usize {
        self.iso.len()
    }

    /// The generators of the non-random part as (physical, canonical) pairs.
    fn generators(&self) -> Vec<Tracked> {
        let k = self.k;
        let mut out = Vec::new();
        for s in &self.stabilizers {
            out.push(Tracked {
                d: s.clone(),
                v: Op::identity(k),
            });
        }
        for (i, (a, b)) in self.pairs.iter().enumerate() {
            out.push(Tracked {
                d: a.clone(),
                v: Op::single_x(k, i),
            });
            out.push(Tracked {
                d: b.clone(),
                v: Op::single_z(k, i),
            });
        }
        let g = self.g();
        for (j, e) in self.iso.iter().enumerate() {
            out.push(Tracked {
                d: e.clone(),
                v: Op::single_z(k, g + j),
            });
        }
        out
    }

    /// `E[a][b] = ⟨φ'| X^a Z^b |φ'⟩` for `a` on the pair axes and `b` on the
    /// pair and iso axes, at index `a << (g + c) | b`.
    fn table(&self) -> Vec<Complex64> {
        let (g, l) = (self.g(), self.g() + self.c());
        let low = 1usize << l;
        let mut out = vec![Complex64::new(0.0, 0.0); (1usize << g) * low];
        for a in 0..1usize << g {
            let f = &mut out[a * low..(a + 1) * low];
            for (alpha, amp) in self.phi.iter().enumerate() {
                f[alpha & (low - 1)] += self.phi[alpha ^ a].conj() * amp;
            }
            walsh_hadamard(f);
        }
        out
    }

    /// Calls `visit(physical, expectation)` for every element of the
    /// non-random group (`2^(s + 2g + c)` of them), the physical operator
    /// being `X^x Z^z` up to the phase absorbed in the expectation.
    fn for_each_element(&self, mut visit: impl FnMut(&Op, Complex64)) {
        let table = self.table();
        let l = self.g() + self.c();
        let gens = self.generators();
        let mut cur = Tracked {
            d: Op::identity(self.phys),
            v: Op::identity(self.k),
        };
        let total = 1u64 << gens.len();
        for step in 0..total {
            if step > 0 {
                let t = step.trailing_zeros() as usize;
                cur.times(&gens[t]);
            }
            let (a, b) = cur.v.low_bits();
            debug_assert!(a >> self.g() == 0 && b >> l == 0);
            let e = table[a << l | b] * i_pow(cur.v.phase) * i_pow(4 - cur.d.phase);
            visit(&cur.d, e);
        }
    }
}

fn i_pow(e: u8) -> Complex64 {
    match e % 4 {
        0 => Complex64::new(1.0, 0.0),
        1 => Complex64::new(0.0, 1.0),
        2 => Complex64::new(-1.0, 0.0),
        _ => Complex64::new(0.0, -1.0),
    }
}

/// In-place Walsh–Hadamard transform: `f[b] ← Σ_α (−1)^{b·α} f[α]`.
fn walsh_hadamard<T>(f: &mut [T])
where
    T: Copy + std::ops::Add<Output = T> + std::ops::Sub<Output = T>,
{
    let mut h = 1;
    while h < f.len() {
        for i in (0..f.len()).step_by(2 * h) {
            for j in i..i + h {
                let (a, b) = (f[j], f[j + h]);
                f[j] = a + b;
                f[j + h] = a - b;
            }
        }
        h *= 2;
    }
}

/// Linear equations over GF(2) in reduced form, for the lexicographically
/// smallest solution.
struct Gf2 {
    rows: Vec<(Vec<u64>, bool, usize)>,
}

impl Gf2 {
    fn reduce(&self, mut v: Vec<u64>, mut rhs: bool) -> (Vec<u64>, bool) {
        for (r, b, p) in &self.rows {
            if bit(&v, *p) {
                v.iter_mut().zip(r).for_each(|(a, c)| *a ^= c);
                rhs ^= b;
            }
        }
        (v, rhs)
    }

    /// Adds `v·x = rhs`; false if inconsistent.
    fn add(&mut self, v: Vec<u64>, rhs: bool) -> bool {
        let (v, rhs) = self.reduce(v, rhs);
        let Some(p) = v
            .iter()
            .enumerate()
            .find(|(_, w)| **w != 0)
            .map(|(i, w)| i * 64 + w.trailing_zeros() as usize)
        else {
            return !rhs;
        };
        for (r, b, _) in self.rows.iter_mut() {
            if bit(r, p) {
                r.iter_mut().zip(&v).for_each(|(a, c)| *a ^= c);
                *b ^= rhs;
            }
        }
        self.rows.push((v, rhs, p));
        true
    }

    /// The solution setting each variable of `order` to 0 when still free,
    /// first to last, then the other variables. `None` if inconsistent.
    fn smallest(mut self, num_vars: usize, order: &[usize]) -> Vec<bool> {
        let unit = |q: usize| {
            let mut v = vec![0u64; num_vars.div_ceil(64).max(1)];
            set(&mut v, q);
            v
        };
        let rest = (0..num_vars).filter(|q| !order.contains(q));
        for q in order.iter().copied().chain(rest) {
            let (v, _) = self.reduce(unit(q), false);
            if v.iter().any(|&w| w != 0) {
                self.add(unit(q), false);
            }
        }
        (0..num_vars)
            .map(|q| self.reduce(unit(q), false).1)
            .collect()
    }
}

/// The amplitude display's data: see [`GeneralizedTableau::largest_conditional_ket`].
#[derive(Clone, Debug)]
pub struct ConditionalKet {
    /// `⟨x|_rest ψ⟩` over the qubits of interest (bit `j` is `qubits[j]`), for
    /// the basis state `x` of the other qubits with the largest weight. Up to a
    /// global phase.
    pub ket: Vec<Complex64>,
    /// `Σ_x' |⟨ket| ⟨x'|_rest ψ⟩|²` over all basis states `x'` of the rest.
    pub quality: f64,
}

/// Relative weight difference under which conditional kets count as tied.
const TIE_TOLERANCE: f64 = 1e-6;

impl GeneralizedTableau<ActiveDormant<DenseState>> {
    /// Row-reduces the generators (physical operators with their conjugates).
    fn reduce(&self, gens: Vec<Tracked>, phys: usize) -> Reduction {
        let active = self.state.active().to_vec();
        let k = active.len();
        let n = self.num_qubits();
        let mut is_active = vec![0u64; n.div_ceil(64).max(1)];
        for &q in &active {
            set(&mut is_active, q);
        }
        let dormant_x = |v: &Op| -> Option<usize> {
            v.x.iter()
                .zip(&is_active)
                .enumerate()
                .find(|(_, (x, m))| *x & !*m != 0)
                .map(|(i, (x, m))| i * 64 + (x & !m).trailing_zeros() as usize)
        };
        // Random: products with an X on a dormant qubit.
        let mut pivots: Vec<(usize, Tracked)> = Vec::new();
        let mut rest = Vec::new();
        for mut t in gens {
            for (col, p) in &pivots {
                if bit(&t.v.x, *col) {
                    t.times(p);
                }
            }
            match dormant_x(&t.v) {
                Some(col) => pivots.push((col, t)),
                None => rest.push(t),
            }
        }
        // On χ = φ ⊗ |0…0⟩ the dormant Z factors are +1: keep the active axes.
        let rest: Vec<Tracked> = rest
            .into_iter()
            .map(|t| Tracked {
                v: t.v.restrict(&active),
                d: t.d,
            })
            .collect();
        // Stabilizers: products that are ±1 on the axes.
        let mut basis: Vec<(usize, Tracked)> = Vec::new();
        let mut stabilizers = Vec::new();
        let col_bit = |v: &Op, col: usize| {
            if col < k {
                bit(&v.x, col)
            } else {
                bit(&v.z, col - k)
            }
        };
        for mut t in rest {
            for (col, b) in &basis {
                if col_bit(&t.v, *col) {
                    t.times(b);
                }
            }
            match (0..2 * k).find(|&col| col_bit(&t.v, col)) {
                Some(col) => basis.push((col, t)),
                None => {
                    debug_assert!(t.v.phase % 2 == 0);
                    let mut d = t.d;
                    d.phase = (d.phase + t.v.phase) % 4; // ⟨d⟩ = i^phase(v) = ±1
                    stabilizers.push(d);
                }
            }
        }
        let (pairs, iso) = normal_form(basis.into_iter().map(|(_, t)| t).collect());
        // T maps the pairs to (X_i, Z_i) and the iso elements to Z_{g+j}.
        let mut phi = self.state.phi().amplitudes().to_vec();
        let norm: f64 = phi.iter().map(|a| a.norm_sqr()).sum::<f64>().sqrt();
        phi.iter_mut().for_each(|a| *a /= norm);
        if k > 0 {
            let image_pairs = pairs
                .iter()
                .map(|(a, b)| (a.v.clone(), b.v.clone()))
                .collect();
            let image_iso: Vec<Op> = iso.iter().map(|e| e.v.clone()).collect();
            let axes = complete(k, image_pairs, &image_iso, |o| o);
            let mut rows: Vec<(Vec<bool>, Vec<bool>, bool)> =
                axes.iter().map(|(x, _)| x.row(k)).collect();
            rows.extend(axes.iter().map(|(_, z)| z.row(k)));
            InverseTableau::from_rows(k, &rows).apply_to(&mut phi);
        }
        Reduction {
            stabilizers,
            pairs: pairs.into_iter().map(|(a, b)| (a.d, b.d)).collect(),
            iso: iso.into_iter().map(|e| e.d).collect(),
            random: pivots.len(),
            phi,
            k,
            phys,
        }
    }

    /// Generators `X_j` (if `with_x`) and `Z_j` for physical `qubits[j]`.
    fn generators_on(&self, qubits: &[usize], with_x: bool) -> Vec<Tracked> {
        let (m, n) = (qubits.len(), self.num_qubits());
        let mut gens = Vec::new();
        for (j, &q) in qubits.iter().enumerate() {
            if with_x {
                gens.push(Tracked {
                    d: Op::single_x(m, j),
                    v: Op::from_row(self.tableau.ix(q), n),
                });
            }
            gens.push(Tracked {
                d: Op::single_z(m, j),
                v: Op::from_row(self.tableau.iz(q), n),
            });
        }
        gens
    }

    /// The probabilities of the `2^m` outcomes of measuring `Z` on `qubits`
    /// (bit `j` of an outcome is `qubits[j]`). Exact; leaves the state
    /// unchanged. `O(2^k · k² + 2^m · m)` for `k` active qubits.
    pub fn z_distribution(&self, qubits: &[usize]) -> Vec<f64> {
        let m = qubits.len();
        assert!(m <= 30, "too many qubits for a distribution");
        let red = self.reduce(self.generators_on(qubits, false), qubits.len());
        debug_assert!(red.pairs.is_empty(), "Z strings commute");
        let mut w = vec![0.0; 1usize << m];
        red.for_each_element(|d, e| {
            w[d.low_bits().1] = e.re;
        });
        walsh_hadamard(&mut w);
        let scale = 1.0 / (1u64 << m) as f64;
        w.iter().map(|&v| (v * scale).max(0.0)).collect()
    }

    /// The reduced density matrix of `qubits`, `ρ[row · 2^m + col]` (bit `j`
    /// of an index is `qubits[j]`). Exact; leaves the state unchanged. Its
    /// work grows as `4^m`, so `m` is limited to 10.
    pub fn reduced_density_matrix(&self, qubits: &[usize]) -> Vec<Complex64> {
        let m = qubits.len();
        assert!(m <= 10, "too many qubits for a density matrix");
        let d = 1usize << m;
        let red = self.reduce(self.generators_on(qubits, true), qubits.len());
        let mut rho = vec![Complex64::new(0.0, 0.0); d * d];
        let scale = 1.0 / d as f64;
        // ρ = 2^-m Σ_Q conj(⟨Q⟩) Q over Q = X^a Z^b, with Q|c⟩ = (−1)^{b·c} |c ⊕ a⟩.
        red.for_each_element(|op, e| {
            let (a, b) = op.low_bits();
            let coef = e.conj() * scale;
            for col in 0..d {
                let sign = if (b & col).count_ones() % 2 == 1 {
                    -1.0
                } else {
                    1.0
                };
                rho[(col ^ a) * d + col] += coef * sign;
            }
        });
        rho
    }

    /// The amplitude display of `qubits`: the conditional ket `⟨x|_rest ψ⟩`
    /// for the basis state `x` of all other qubits with the largest weight,
    /// and its overlap with the others (see [`ConditionalKet`]). Ties (within
    /// a relative [`TIE_TOLERANCE`]) go to the smallest `x` in `priority`
    /// order: the first qubit of `priority` is the most significant bit, and
    /// qubits not listed come last. `None` when it would take more than
    /// `budget` amplitude operations.
    pub fn largest_conditional_ket(
        &self,
        qubits: &[usize],
        priority: &[usize],
        budget: f64,
    ) -> Option<ConditionalKet> {
        let n = self.num_qubits();
        let m = qubits.len();
        assert!(m <= 24, "too many qubits for a ket");
        let k = self.state.active().len() as f64;
        if 2f64.powf(k) * (3.0 * k * k + 8.0) > budget {
            return None;
        }
        let others: Vec<usize> = (0..n).filter(|q| !qubits.contains(q)).collect();
        let var = |q: usize| others.iter().position(|&o| o == q);

        // The weights of the outcomes x of Z on the other qubits.
        let red = self.reduce(self.generators_on(&others, false), others.len());
        let c = red.c();
        let mut marginal = vec![0.0; 1usize << c];
        for (alpha, a) in red.phi.iter().enumerate() {
            marginal[alpha & ((1usize << c) - 1)] += a.norm_sqr();
        }
        let best = marginal.iter().cloned().fold(0.0, f64::max);
        let order: Vec<usize> = priority.iter().filter_map(|&q| var(q)).collect();
        let mut x_best: Option<Vec<bool>> = None;
        for u in (0..marginal.len())
            .filter(|&u| marginal[u] >= best * (1.0 - TIE_TOLERANCE))
            .take(64)
        {
            let mut eqs = Gf2 { rows: Vec::new() };
            let mut ok = true;
            for s in &red.stabilizers {
                ok &= eqs.add(s.z.clone(), s.negative());
            }
            for (j, e) in red.iso.iter().enumerate() {
                ok &= eqs.add(e.z.clone(), ((u >> j) & 1 == 1) ^ e.negative());
            }
            if !ok {
                continue;
            }
            let x = eqs.smallest(others.len(), &order);
            let better = match &x_best {
                None => true,
                Some(prev) => order
                    .iter()
                    .find(|&&q| prev[q] != x[q])
                    .is_some_and(|&q| !x[q]),
            };
            if better {
                x_best = Some(x);
            }
        }
        let x = x_best?;
        let weight = best / 2f64.powi(red.random as i32);

        // The conditional state on `qubits`, pure once the others are fixed.
        let mut fork = self.fork(Some(0));
        fork.stop_tracking_global_phase();
        for (j, &q) in others.iter().enumerate() {
            if fork.project_z(q, x[j]) == 0.0 {
                return None;
            }
        }
        let pure = fork.reduce(fork.generators_on(qubits, true), m);
        let ket_unit = pure_state(&pure, m)?;
        let scale = weight.sqrt();
        let ket: Vec<Complex64> = ket_unit.iter().map(|a| a * scale).collect();

        // quality = ⟨ket| ρ |ket⟩ with ρ = U (|0⟩⟨0| ⊗ σ ⊗ I/2^r) U†.
        let full = self.reduce(self.generators_on(qubits, true), qubits.len());
        let (g, s, c) = (full.g(), full.stabilizers.len(), full.c());
        let r = m - g - s - c;
        if 2f64.powi((r + full.k) as i32) > budget {
            return None;
        }
        let u = canonical_frame(&full, m);
        let mut w = ket.clone();
        u.apply_to(&mut w);
        let pair_mask = (1usize << g) - 1;
        let beta_count = 1usize << (full.k - g - c);
        let mut quality = 0.0;
        for iso_val in 0..1usize << c {
            for rest in 0..1usize << r {
                let base = (iso_val << (g + s)) | (rest << (g + s + c));
                for beta in 0..beta_count {
                    let mut overlap = Complex64::new(0.0, 0.0);
                    for i in 0..=pair_mask {
                        let phi = full.phi[i | (iso_val << g) | (beta << (g + c))];
                        overlap += w[base | i].conj() * phi;
                    }
                    quality += overlap.norm_sqr();
                }
            }
        }
        quality /= 2f64.powi(r as i32);
        Some(ConditionalKet { ket, quality })
    }
}

/// The Clifford `U` on the `m` physical qubits of a reduction with
/// `U Z_a U†` = the stabilizers, pairs and iso elements on the axes
/// `[pairs | stabilizers | iso | rest]`, as an inverse tableau: `apply_to`
/// gives `U† v`, `apply_inverse_to` gives `U v`.
fn canonical_frame(red: &Reduction, m: usize) -> InverseTableau {
    let pairs: Vec<(Op, Op)> = red.pairs.clone();
    let iso: Vec<Op> = red.stabilizers.iter().chain(&red.iso).cloned().collect();
    let axes = complete(m, pairs, &iso, |o| o);
    let mut rows: Vec<(Vec<bool>, Vec<bool>, bool)> = axes.iter().map(|(x, _)| x.row(m)).collect();
    rows.extend(axes.iter().map(|(_, z)| z.row(m)));
    InverseTableau::from_rows(m, &rows)
}

/// The pure state on `m` qubits described by `red` (whose qubits are
/// unentangled from everything else), normalized, up to a global phase.
fn pure_state(red: &Reduction, m: usize) -> Option<Vec<Complex64>> {
    let (g, s, c) = (red.g(), red.stabilizers.len(), red.c());
    if g + s + c != m {
        return None; // not pure: shouldn't happen once the other qubits are fixed
    }
    // φ' = θ (pair axes) ⊗ (a basis state on the iso axes) ⊗ (the rest).
    let pairs = 1usize << g;
    let mut best_beta = 0;
    let mut best_weight = -1.0;
    for beta in 0..red.phi.len() >> g {
        let wgt: f64 = (0..pairs)
            .map(|i| red.phi[i | (beta << g)].norm_sqr())
            .sum();
        if wgt > best_weight {
            best_weight = wgt;
            best_beta = beta;
        }
    }
    let norm = best_weight.sqrt();
    let iso_val = best_beta & ((1usize << c) - 1);
    let mut w = vec![Complex64::new(0.0, 0.0); 1usize << m];
    for i in 0..pairs {
        w[i | (iso_val << (g + s))] = red.phi[i | (best_beta << g)] / norm;
    }
    canonical_frame(red, m).apply_inverse_to(&mut w);
    Some(w)
}
