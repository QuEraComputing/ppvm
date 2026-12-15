// SPDX-FileCopyrightText: 2026 The PPVM Authors
// SPDX-License-Identifier: Apache-2.0

//! Heisenberg rotations, with reduction and truncation left to the caller.
//! Two-site generators drop lost sites, leaving a rotation on the survivor.
//! For CRx, terms with a lost control are unchanged; a lost target leaves
//! Rz(-theta/2) on the control.

use num::One;

use ppvm_traits_2::{
    Angle, CRx, Coefficient, Pauli, PauliBits, RotXY, RotationOne, RotationOneBatch, RotationTwo,
    RotationTwoBatch, Support, TGate, U3Gate, loss::LossInfo,
};

use crate::{BranchInPlace, Sum};

impl<S, P, A> RotationOne<S::Coeff, A> for Sum<S, P>
where
    S: BranchInPlace,
    S::Key: PauliBits + LossInfo,
    A: Angle<S::Coeff>,
{
    #[inline]
    fn rotate_1(&mut self, axis: Pauli, qubit: usize, theta: A) {
        self.check_qubit(qubit);
        if axis == Pauli::I {
            return;
        }
        let (sin, cos) = theta.sin_cos();
        let (anti, neg) = sign_masks(axis);
        let [x, z] = axis.xz_bits();
        self.storage.branch_in_place(|key, coeff| {
            let code = key.pauli_code(qubit);
            if key.is_lost(qubit) || anti >> code & 1 == 0 {
                return None;
            }
            let mut branch = coeff.mul_sign(1 - 2 * (neg >> code & 1) as i8);
            branch *= &sin;
            *coeff *= &cos;
            Some((key.toggled_bits(qubit, x, z), branch))
        });
    }
}

impl<S: Support, P, A> RotationOneBatch<S::Coeff, A> for Sum<S, P>
where
    Self: RotationOne<S::Coeff, A>,
    A: Angle<S::Coeff>,
{
}

impl<S, P, A> RotationTwo<S::Coeff, A> for Sum<S, P>
where
    S: BranchInPlace,
    S::Key: PauliBits + LossInfo,
    A: Angle<S::Coeff>,
{
    /// Every named two-qubit rotation (`rxx`, `ryy`, `rxz`, ...) takes this
    /// trait-default path.
    #[inline]
    fn rotate_2(&mut self, axis_a: Pauli, axis_b: Pauli, a: usize, b: usize, theta: A) {
        self.check_pair(a, b);
        let (sin, cos) = theta.sin_cos();
        let (anti, neg) = pair_masks(sign_masks(axis_a), sign_masks(axis_b));
        let (bits_a, bits_b) = (axis_a.xz_bits(), axis_b.xz_bits());
        self.storage.branch_in_place(|key, coeff| {
            // A lost site acts as `I`: it drops out, leaving a rotation on the
            // survivor.
            let (keep_a, keep_b) = (!key.is_lost(a), !key.is_lost(b));
            let code = (keep_a as u8 * key.pauli_code(a)) | (keep_b as u8 * key.pauli_code(b)) << 2;
            if anti >> code & 1 == 0 {
                return None;
            }
            let mut branch = coeff.mul_sign(1 - 2 * (neg >> code & 1) as i8);
            branch *= &sin;
            *coeff *= &cos;
            let (toggle_a, toggle_b) = (bits_a.map(|t| t & keep_a), bits_b.map(|t| t & keep_b));
            Some((key.toggled_bits2(a, toggle_a, b, toggle_b), branch))
        });
    }
}

impl<S: Support, P, A> RotationTwoBatch<S::Coeff, A> for Sum<S, P>
where
    Self: RotationTwo<S::Coeff, A>,
    A: Angle<S::Coeff>,
{
}

impl<S: Support, P> TGate for Sum<S, P>
where
    Self: RotationOne<S::Coeff, f64>,
    f64: Angle<S::Coeff>,
{
    fn t(&mut self, qubit: usize) {
        self.rz(qubit, std::f64::consts::FRAC_PI_4);
    }

    fn t_dag(&mut self, qubit: usize) {
        self.rz(qubit, -std::f64::consts::FRAC_PI_4);
    }
}

impl<S: Support, P, A> U3Gate<S::Coeff, A> for Sum<S, P>
where
    Self: RotationOne<S::Coeff, A>,
    A: Angle<S::Coeff>,
{
    fn u3(&mut self, qubit: usize, theta: A, phi: A, lambda: A) {
        // U3 = Rz(phi) Ry(theta) Rz(lambda); propagate in Heisenberg order.
        self.rz(qubit, phi);
        self.ry(qubit, theta);
        self.rz(qubit, lambda);
    }
}

impl<S: BranchInPlace, P, A> RotXY<S::Coeff, A> for Sum<S, P>
where
    S::Key: PauliBits + LossInfo,
    A: Angle<S::Coeff>,
{
    // Keep this larger fused loop out of callers containing many other gates.
    #[inline(never)]
    fn r(&mut self, qubit: usize, axis_angle: A, theta: A) {
        self.check_qubit(qubit);
        let (axis_sin, axis_cos) = axis_angle.sin_cos();
        let (sin, cos) = theta.sin_cos();
        // Compose Rz(phi), Rx(theta), Rz(-phi) once, outside the term loop.
        // Subscripts name input/output Paulis: yx = xy, zx = -xz, zy = -yz.
        let sin_squared = axis_sin.clone() * axis_sin.clone();
        let cos_squared = axis_cos.clone() * axis_cos.clone();
        let xx = cos_squared.clone() + sin_squared.clone() * cos.clone();
        let yy = sin_squared + cos_squared * cos.clone();
        let xy = axis_cos.clone() * axis_sin.clone() * (S::Coeff::one() - cos.clone());
        let xz = axis_sin * sin.clone();
        let yz = -(axis_cos * sin);
        self.storage.branch_in_place(|key, coeff| {
            if key.is_lost(qubit) {
                return [None, None].into_iter().flatten();
            }
            let x = key.x_bit(qubit);
            let z = key.z_bit(qubit);
            // X/Y/Z each retain two branches, including exact zeros.
            let (diagonal, first, second, [first_mask, second_mask]) = match (x, z) {
                (true, false) => (&xx, xy.clone(), xz.clone(), [[false, true], [true, true]]),
                (true, true) => (&yy, xy.clone(), yz.clone(), [[false, true], [true, false]]),
                (false, true) => (
                    &cos,
                    -xz.clone(),
                    -yz.clone(),
                    [[true, true], [true, false]],
                ),
                (false, false) => return [None, None].into_iter().flatten(),
            };
            let first = coeff.clone() * first;
            let second = coeff.clone() * second;
            *coeff *= diagonal;
            [
                Some((key.toggled_bits(qubit, first_mask[0], first_mask[1]), first)),
                Some((
                    key.toggled_bits(qubit, second_mask[0], second_mask[1]),
                    second,
                )),
            ]
            .into_iter()
            .flatten()
        });
    }
}

impl<S: BranchInPlace, P, A> CRx<S::Coeff, A> for Sum<S, P>
where
    S::Key: PauliBits + LossInfo,
    A: Angle<S::Coeff> + std::ops::Mul<f64, Output = A>,
{
    fn crx(&mut self, control: usize, target: usize, theta: A) {
        self.check_pair(control, target);
        // |1><1| ⊗ X = (IX - ZX)/2. Skip lost controls in both passes
        // instead of creating branches that only cancel after the second pass.
        let (sin, cos) = (theta * 0.5).sin_cos();
        let (x_anti, x_neg) = sign_masks(Pauli::X);
        self.storage.branch_in_place(|key, coeff| {
            let code = key.pauli_code(target);
            if key.is_lost(control) || key.is_lost(target) || x_anti >> code & 1 == 0 {
                return None;
            }
            let mut branch = coeff.mul_sign(1 - 2 * (x_neg >> code & 1) as i8);
            branch *= &sin;
            *coeff *= &cos;
            Some((key.toggled_bits(target, true, false), branch))
        });
        // The second pass rotates with the opposite sign.
        let sin = -sin;
        let (anti, neg) = pair_masks(sign_masks(Pauli::Z), (x_anti, x_neg));
        let (z, x) = (Pauli::Z.xz_bits(), Pauli::X.xz_bits());
        self.storage.branch_in_place(|key, coeff| {
            if key.is_lost(control) {
                return None;
            }
            // A lost target acts as `I`, leaving Rz on the control.
            let keep_target = !key.is_lost(target);
            let code = key.pauli_code(control) | (keep_target as u8 * key.pauli_code(target)) << 2;
            if anti >> code & 1 == 0 {
                return None;
            }
            let mut branch = coeff.mul_sign(1 - 2 * (neg >> code & 1) as i8);
            branch *= &sin;
            *coeff *= &cos;
            let toggle_target = x.map(|t| t & keep_target);
            Some((key.toggled_bits2(control, z, target, toggle_target), branch))
        });
    }
}

/// Branch masks of a rotation about `axis`, one bit per packed site code
/// (`0=I, 1=X, 2=Z, 3=Y`): `anti` marks the codes that anticommute with
/// `axis`, and `neg` those among them for which `-i * site * axis` is negative.
#[inline(always)]
fn sign_masks(axis: Pauli) -> (u16, u16) {
    // Codes with an x bit (X, Y) and with a z bit (Z, Y).
    const X: u16 = 0b1010;
    const Z: u16 = 0b1100;
    // Broadcast the axis bits to all-ones or zero.
    let [ax, az] = axis.xz_bits().map(|bit| (bit as u16).wrapping_neg());
    let anti = (X & az) ^ (Z & ax);
    // -i * site * axis is negative exactly when the axis follows the site in
    // the cycle X -> Z -> Y -> X; the successor of (x, z) is (z, x ^ z).
    let neg = anti & !(ax ^ Z) & !(az ^ X ^ Z);
    (anti, neg)
}

/// Branch masks of a two-site rotation, indexed by `code_a | code_b << 2`. The
/// pair anticommutes when exactly one site does; the commuting site is `I` or
/// equals its axis, so it contributes phase `+1`.
#[inline(always)]
fn pair_masks((anti_a, neg_a): (u16, u16), (anti_b, neg_b): (u16, u16)) -> (u16, u16) {
    // Site a indexes within a nibble, site b selects the nibble.
    let repeat = |mask: u16| mask * 0x1111;
    let spread = |mask: u16| -> u16 { (0..4).map(|c| (mask >> c & 1) * (0xF << (4 * c))).sum() };
    let anti = repeat(anti_a) ^ spread(anti_b);
    (anti, anti & (repeat(neg_a) | spread(neg_b)))
}
