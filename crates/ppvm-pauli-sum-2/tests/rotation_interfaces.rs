// SPDX-FileCopyrightText: 2026 The PPVM Authors
// SPDX-License-Identifier: Apache-2.0

use approx::assert_abs_diff_eq;
use num::Complex;
use ppvm_pauli_sum_2::{CoefficientThreshold, LossyPauliSum, PauliSum, PauliWord};
use ppvm_traits_2::{
    Angle, CRx, Pauli, RotXY, RotationOne, RotationOneBatch, RotationTwo, RotationTwoBatch, TGate,
    U3Gate,
};

const AXES: [(Pauli, char); 4] = [
    (Pauli::I, 'I'),
    (Pauli::X, 'X'),
    (Pauli::Y, 'Y'),
    (Pauli::Z, 'Z'),
];
type C = Complex<f64>;
type Matrix = [[C; 4]; 4];

fn multiply(a: Matrix, b: Matrix) -> Matrix {
    std::array::from_fn(|i| std::array::from_fn(|j| (0..4).map(|k| a[i][k] * b[k][j]).sum()))
}

fn pauli(a: Pauli, b: Pauli) -> Matrix {
    fn entry(p: Pauli, i: usize, j: usize) -> C {
        match p {
            Pauli::I => C::new((i == j) as u8 as f64, 0.0),
            Pauli::X => C::new((i != j) as u8 as f64, 0.0),
            Pauli::Y if i != j => C::new(0.0, if i == 0 { -1.0 } else { 1.0 }),
            Pauli::Z if i == j => C::new(if i == 0 { 1.0 } else { -1.0 }, 0.0),
            _ => C::new(0.0, 0.0),
        }
    }
    std::array::from_fn(|i| {
        std::array::from_fn(|j| entry(a, i / 2, j / 2) * entry(b, i % 2, j % 2))
    })
}

fn rotation(a: Pauli, b: Pauli, theta: f64) -> Matrix {
    let generator = pauli(a, b);
    let identity = pauli(Pauli::I, Pauli::I);
    std::array::from_fn(|i| {
        std::array::from_fn(|j| {
            identity[i][j] * (theta / 2.0).cos() - C::i() * generator[i][j] * (theta / 2.0).sin()
        })
    })
}

fn observable() -> PauliSum<C> {
    let mut sum = PauliSum::new(2);
    for (i, (_, a)) in AXES.iter().enumerate() {
        for (j, (_, b)) in AXES.iter().enumerate() {
            sum += (
                format!("{a}{b}").as_str(),
                C::new((i * 4 + j + 1) as f64, i as f64 - j as f64),
            );
        }
    }
    sum
}

fn matrix(sum: &PauliSum<C>) -> Matrix {
    let mut out = [[C::new(0.0, 0.0); 4]; 4];
    for (a, ca) in AXES {
        for (b, cb) in AXES {
            let key = PauliWord::from(format!("{ca}{cb}").as_str());
            let coeff = sum.get(&key).unwrap_or_default();
            let term = pauli(a, b);
            for i in 0..4 {
                for j in 0..4 {
                    out[i][j] += coeff * term[i][j];
                }
            }
        }
    }
    out
}

fn check_conjugation(sum: &PauliSum<C>, unitary: Matrix) {
    let adjoint = std::array::from_fn(|i| std::array::from_fn(|j| unitary[j][i].conj()));
    let expected = multiply(multiply(adjoint, matrix(&observable())), unitary);
    let actual = matrix(sum);
    for i in 0..4 {
        for j in 0..4 {
            assert_abs_diff_eq!(actual[i][j], expected[i][j], epsilon = 1e-12);
        }
    }
}

#[test]
fn all_two_qubit_axes_match_dense_conjugation() {
    for (a, _) in AXES {
        for (b, _) in AXES {
            for theta in [0.0, 0.37, -0.81] {
                let mut sum = observable();
                sum.rotate_2(a, b, 0, 1, theta);
                check_conjugation(&sum, rotation(a, b, theta));
            }
        }
    }
}

#[test]
fn lost_sites_reduce_to_surviving_rotation() {
    for (a, _) in AXES {
        for (b, _) in AXES {
            for word in ["LX", "LY", "LZ", "XL", "YL", "ZL", "LL"] {
                let mut sum = LossyPauliSum::<f64>::new(2);
                sum += (word, 2.0);
                let mut expected = sum.clone();
                if word.starts_with('L') {
                    expected.rotate_1(b, 1, 0.37);
                } else {
                    expected.rotate_1(a, 0, 0.37);
                }
                sum.rotate_2(a, b, 0, 1, 0.37);
                assert_abs_diff_eq!(sum, expected, epsilon = 1e-12);
            }
        }
    }
}

#[test]
fn u3_matches_dense_unitary() {
    let mut sum = observable();
    sum.u3(1, 0.37, -0.51, 0.82);
    let phi = rotation(Pauli::I, Pauli::Z, -0.51);
    let theta = rotation(Pauli::I, Pauli::Y, 0.37);
    let lambda = rotation(Pauli::I, Pauli::Z, 0.82);
    check_conjugation(&sum, multiply(multiply(phi, theta), lambda));
}

#[test]
fn xy_rotation_matches_dense_unitary() {
    // Angle values need neither Neg nor Clone.
    struct TestAngle(f64);

    impl Angle<C> for TestAngle {
        fn sin_cos(&self) -> (C, C) {
            let (sin, cos) = self.0.sin_cos();
            (C::new(sin, 0.0), C::new(cos, 0.0))
        }
    }

    for axis_angle in [0.0, 0.51, -0.82] {
        for theta in [0.0, 0.37, -0.63] {
            let mut sum = observable();
            sum.r(1, TestAngle(axis_angle), TestAngle(theta));
            let mut numeric = observable();
            numeric.r(1, axis_angle, theta);
            assert_abs_diff_eq!(sum, numeric, epsilon = 1e-12);
            let forward = rotation(Pauli::I, Pauli::Z, axis_angle);
            let x = rotation(Pauli::I, Pauli::X, theta);
            let backward = rotation(Pauli::I, Pauli::Z, -axis_angle);
            check_conjugation(&sum, multiply(multiply(forward, x), backward));
        }
    }
}

#[test]
fn t_matches_dense_unitary_and_t_dag_inverts_it() {
    let mut sum = observable();
    sum.t(1);
    check_conjugation(
        &sum,
        rotation(Pauli::I, Pauli::Z, std::f64::consts::FRAC_PI_4),
    );
    sum.t_dag(1);
    assert_abs_diff_eq!(sum, observable(), epsilon = 1e-12);
}

#[test]
fn crx_matches_dense_unitary() {
    for theta in [0.0, 0.37, -0.81] {
        let mut sum = observable();
        sum.crx(0, 1, theta);
        // Identity for control=0, Rx for control=1.
        let rx = rotation(Pauli::I, Pauli::X, theta);
        let mut unitary = pauli(Pauli::I, Pauli::I);
        for i in 2..4 {
            unitary[i][2..4].copy_from_slice(&rx[i][2..4]);
        }
        check_conjugation(&sum, unitary);
    }
}

#[test]
fn single_batches_match_ordered_scalar_calls() {
    type Single = fn(&mut PauliSum<C>, usize, f64);
    type Singles = fn(&mut PauliSum<C>, &[usize], f64);
    let singles: [(Single, Singles); 3] = [
        (PauliSum::rx, PauliSum::rx_many),
        (PauliSum::ry, PauliSum::ry_many),
        (PauliSum::rz, PauliSum::rz_many),
    ];
    for (scalar, batch) in singles {
        let mut sum = observable();
        let mut expected = sum.clone();
        batch(&mut sum, &[1, 0, 1], 0.37);
        for q in [1, 0, 1] {
            scalar(&mut expected, q, 0.37);
        }
        assert_abs_diff_eq!(sum, expected, epsilon = 1e-12);
    }
}

#[test]
fn pair_batches_match_ordered_scalar_calls() {
    type Pair = fn(&mut PauliSum<C>, usize, usize, f64);
    type Pairs = fn(&mut PauliSum<C>, &[(usize, usize)], f64);
    let pairs: [(Pair, Pairs); 9] = [
        (PauliSum::rxx, PauliSum::rxx_many),
        (PauliSum::rxy, PauliSum::rxy_many),
        (PauliSum::rxz, PauliSum::rxz_many),
        (PauliSum::ryx, PauliSum::ryx_many),
        (PauliSum::ryy, PauliSum::ryy_many),
        (PauliSum::ryz, PauliSum::ryz_many),
        (PauliSum::rzx, PauliSum::rzx_many),
        (PauliSum::rzy, PauliSum::rzy_many),
        (PauliSum::rzz, PauliSum::rzz_many),
    ];
    for (scalar, batch) in pairs {
        let mut sum = observable();
        let mut expected = sum.clone();
        batch(&mut sum, &[(0, 1), (1, 0)], 0.37);
        scalar(&mut expected, 0, 1, 0.37);
        scalar(&mut expected, 1, 0, 0.37);
        assert_abs_diff_eq!(sum, expected, epsilon = 1e-12);
    }
}

#[test]
fn t_batches_invert_each_other() {
    let mut sum = observable();
    sum.t_many(&[0, 1]);
    sum.t_dag_many(&[0, 1]);
    assert_abs_diff_eq!(sum, observable(), epsilon = 1e-12);
}

#[test]
fn invalid_pairs_panic_before_mutation() {
    use std::panic::{AssertUnwindSafe, catch_unwind};
    for (a, b) in [(0, 0), (0, 2), (2, 0)] {
        let mut sum = observable();
        assert!(catch_unwind(AssertUnwindSafe(|| sum.rxx(a, b, 0.37))).is_err());
        assert_eq!(sum, observable());
        assert!(catch_unwind(AssertUnwindSafe(|| sum.crx(a, b, 0.37))).is_err());
        assert_eq!(sum, observable());
    }
    let mut empty = PauliSum::<f64>::new(0);
    assert!(catch_unwind(AssertUnwindSafe(|| empty.rzz(0, 1, 0.37))).is_err());
}

#[test]
fn two_qubit_zero_branches_remain_until_reduced() {
    let mut sum = PauliSum::<f64>::new(2);
    sum += ("ZI", 2.0);
    sum.rxx(0, 1, 0.0);
    assert_eq!(sum.len(), 2);
    assert_eq!(sum.get(&PauliWord::from("YX")), Some(0.0));
    sum.reduce();
    assert_eq!(sum.len(), 1);
}

#[test]
fn crx_accepts_complex_angles() {
    let mut sum = observable();
    sum.crx(0, 1, C::new(0.37, 0.0));
    let mut expected = observable();
    expected.crx(0, 1, 0.37);
    assert_abs_diff_eq!(sum, expected, epsilon = 1e-12);
}

#[test]
fn crx_skips_lost_controls_and_preserves_lost_target_fallback() {
    let lost_control = [
        (0, 1, ["LI", "LX", "LY", "LZ", "LL"]),
        (1, 0, ["IL", "XL", "YL", "ZL", "LL"]),
    ];
    for (control, target, words) in lost_control {
        for word in words {
            for theta in [0.0, 0.37, -0.81] {
                let mut sum = LossyPauliSum::<C>::new(2);
                sum += (word, C::new(0.3, -0.7));
                let original = sum.clone();
                sum.crx(control, target, theta);
                assert_eq!(sum, original);
            }
        }
    }
    let mut sum = LossyPauliSum::<f64>::new(2);
    sum += ("XL", 1.0);
    let mut expected = sum.clone();
    expected.rz(0, -0.37 / 2.0);
    sum.crx(0, 1, 0.37);
    assert_abs_diff_eq!(sum, expected, epsilon = 1e-12);
}

#[test]
fn crx_keeps_explicit_zeros_and_does_not_truncate() {
    let mut sum = LossyPauliSum::<f64, _>::with_policy(2, CoefficientThreshold { threshold: 10.0 });
    sum += ("LZ", 0.0);
    sum += ("ZY", 1.0);
    sum.crx(0, 1, 0.0);
    assert_eq!(sum.get(&"LZ".into()), Some(0.0));
    assert_eq!(sum.get(&"ZY".into()), Some(1.0));
    // Live-control zero branches remain stored: ZZ, IZ, IY.
    assert_eq!(sum.len(), 5);
    sum.reduce();
    assert_eq!(sum.len(), 1);
    sum.truncate();
    assert!(sum.is_empty());
}

#[test]
fn named_pairs_match_generic_with_loss_and_complex_coefficients() {
    type Gate = fn(&mut LossyPauliSum<C>, usize, usize, f64);
    let gates: [(Pauli, Gate); 3] = [
        (Pauli::X, LossyPauliSum::rxx),
        (Pauli::Y, LossyPauliSum::ryy),
        (Pauli::Z, LossyPauliSum::rzz),
    ];
    let mut original = LossyPauliSum::<C>::new(2);
    for (i, x) in "IXYZL".chars().enumerate() {
        for (j, y) in "IXYZL".chars().enumerate() {
            original += (
                format!("{x}{y}").as_str(),
                C::new(i as f64 - 2.0, j as f64 - 1.0),
            );
        }
    }
    for (axis, gate) in gates {
        for theta in [0.0, 0.37, -0.81] {
            for (a, b) in [(0, 1), (1, 0)] {
                let mut sum = original.clone();
                let mut expected = original.clone();
                expected.rotate_2(axis, axis, a, b, theta);
                gate(&mut sum, a, b, theta);
                assert_abs_diff_eq!(sum, expected, epsilon = 1e-12);
            }
        }
    }
}

#[test]
fn xy_single_pass_matches_composition_and_keeps_zero_branches() {
    for site in [0, 1] {
        for local in "IXYZL".chars() {
            let word = if site == 0 {
                format!("{local}Z")
            } else {
                format!("Z{local}")
            };
            for phi in [0.0, 0.51, -0.81, std::f64::consts::FRAC_PI_2] {
                for theta in [0.0, 1e-8, 0.37, -0.81, std::f64::consts::PI] {
                    for coeff in [C::new(0.0, 0.0), C::new(0.3, -0.7)] {
                        let mut sum = LossyPauliSum::<C, _>::with_policy(
                            2,
                            CoefficientThreshold { threshold: 10.0 },
                        );
                        sum += (word.as_str(), coeff);
                        let mut expected = sum.clone();
                        expected.rz(site, phi);
                        expected.rx(site, theta);
                        expected.rz(site, -phi);
                        sum.r(site, phi, theta);
                        assert_eq!(sum.len(), expected.len());
                        for (key, value) in expected.iter() {
                            assert_abs_diff_eq!(sum.get(&key).unwrap(), value, epsilon = 1e-12);
                        }
                    }
                }
            }
        }
    }
}
