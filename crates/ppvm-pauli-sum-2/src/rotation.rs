// SPDX-FileCopyrightText: 2026 The PPVM Authors
// SPDX-License-Identifier: Apache-2.0

//! Heisenberg rotations, with reduction and truncation left to the caller.
//! Two-site generators drop lost sites, leaving a rotation on the survivor.
//! For CRx, a lost control is unchanged; a lost target leaves
//! Rz(-theta/2) on the control.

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
    fn rotate_1(&mut self, axis: Pauli, qubit: usize, theta: A) {
        self.check_qubit(qubit);
        if axis == Pauli::I {
            return;
        }
        let (sin, cos) = theta.sin_cos();
        self.storage
            .branch_in_place(|key, coeff| single_branch(key, coeff, axis, qubit, &sin, &cos));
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
    #[inline]
    fn rotate_2(&mut self, axis_a: Pauli, axis_b: Pauli, a: usize, b: usize, theta: A) {
        self.check_pair(a, b);
        let (sin, cos) = theta.sin_cos();
        self.storage.branch_in_place(|key, coeff| {
            // A lost site drops out of the generator, preserving the reference's
            // single-qubit fallback on the surviving site.
            let axis_a = if key.is_lost(a) { Pauli::I } else { axis_a };
            let axis_b = if key.is_lost(b) { Pauli::I } else { axis_b };
            let (mask_a, anti_a, negative_a) = local_product(axis_a, key.x_bit(a), key.z_bit(a));
            let (mask_b, anti_b, negative_b) = local_product(axis_b, key.x_bit(b), key.z_bit(b));
            if anti_a == anti_b {
                return None;
            }
            // Exactly one local product anticommutes; the other has phase +1.
            let negative = if anti_a { negative_a } else { negative_b };
            let branch = coeff.clone() * sin.mul_sign(if negative { -1 } else { 1 });
            *coeff *= &cos;
            Some((key.toggled_bits2(a, mask_a, b, mask_b), branch))
        });
    }
}

/// Generator mask, anticommutation, and sign of i * axis * word (when anticommuting).
#[inline]
fn local_product(axis: Pauli, x: bool, z: bool) -> ([bool; 2], bool, bool) {
    match axis {
        Pauli::I => ([false, false], false, false),
        Pauli::X => ([true, false], z, x),
        Pauli::Y => ([true, true], x != z, z),
        Pauli::Z => ([false, true], x, !z),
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
    #[inline]
    fn r(&mut self, qubit: usize, axis_angle: A, theta: A) {
        self.check_qubit(qubit);
        let (sin, cos) = axis_angle.sin_cos();
        self.storage
            .branch_in_place(|key, coeff| single_branch(key, coeff, Pauli::Z, qubit, &sin, &cos));
        self.rx(qubit, theta);
        // sin(-angle) = -sin(angle), cos(-angle) = cos(angle).
        let sin = -sin;
        self.storage
            .branch_in_place(|key, coeff| single_branch(key, coeff, Pauli::Z, qubit, &sin, &cos));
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
        self.storage.branch_in_place(|key, coeff| {
            if key.is_lost(control) {
                return None;
            }
            single_branch(key, coeff, Pauli::X, target, &sin, &cos)
        });
        let sin = -sin;
        self.storage.branch_in_place(|key, coeff| {
            if key.is_lost(control) {
                return None;
            }
            if key.is_lost(target) {
                return single_branch(key, coeff, Pauli::Z, control, &sin, &cos);
            }
            let control_x = key.x_bit(control);
            if control_x == key.z_bit(target) {
                return None;
            }
            // Sign of i * ZX * word when exactly one site anticommutes.
            let negative = if control_x {
                !key.z_bit(control)
            } else {
                key.x_bit(target)
            };
            let branch = coeff.clone() * sin.mul_sign(if negative { -1 } else { 1 });
            *coeff *= &cos;
            Some((
                key.toggled_bits2(control, [false, true], target, [true, false]),
                branch,
            ))
        });
    }
}

// Branch generated by a single-qubit rotation.
#[inline]
fn single_branch<W: PauliBits + LossInfo + Clone, C: Coefficient>(
    key: &W,
    coeff: &mut C,
    axis: Pauli,
    qubit: usize,
    sin: &C,
    cos: &C,
) -> Option<(W, C)> {
    if key.is_lost(qubit) {
        return None;
    }
    let x = key.x_bit(qubit);
    let z = key.z_bit(qubit);
    // Heisenberg conjugation: Rx sends Z to cos(theta) Z + sin(theta) Y.
    let (toggle_x, toggle_z, negative) = match axis {
        Pauli::X if z => (true, false, x),
        Pauli::Y if x != z => (true, true, z),
        Pauli::Z if x => (false, true, !z),
        _ => return None,
    };
    let branch = coeff.clone() * sin.mul_sign(if negative { -1 } else { 1 });
    *coeff *= cos;
    Some((key.toggled_bits(qubit, toggle_x, toggle_z), branch))
}
