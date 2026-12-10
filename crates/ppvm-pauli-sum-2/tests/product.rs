// SPDX-FileCopyrightText: 2026 The PPVM Authors
// SPDX-License-Identifier: Apache-2.0

mod common;

use common::{C, CSum, assert_matrix_eq, assert_same_operator, c, dense, matmul, random_sum, word};
use ppvm_pauli_sum_2::{CoefficientThreshold, PauliSum, PauliWord};

#[test]
fn single_qubit_products_follow_the_pauli_table() {
    let (one, i) = (c(1.0, 0.0), c(0.0, 1.0));
    let table = [
        ("X", "Y", "Z", i),
        ("Y", "Z", "X", i),
        ("Z", "X", "Y", i),
        ("Y", "X", "Z", -i),
        ("Z", "Y", "X", -i),
        ("X", "Z", "Y", -i),
        ("X", "X", "I", one),
        ("Y", "Y", "I", one),
        ("Z", "Z", "I", one),
        ("I", "Y", "Y", one),
    ];
    for (a, b, product, phase) in table {
        let result = &word(a) * &word(b);
        assert_eq!(result.len(), 1, "{a}{b}");
        assert_eq!(result.get(&PauliWord::from(product)), Some(phase), "{a}{b}");
    }
}

#[test]
fn products_match_dense_matrix_multiplication() {
    for seed in 1..=8 {
        let a = random_sum(3, 7, seed);
        let b = random_sum(3, 7, seed + 100);
        assert_matrix_eq(&dense(&(&a * &b)), &matmul(&dense(&a), &dense(&b)));
    }
}

#[test]
fn products_satisfy_ring_identities() {
    let (a, b, d) = (
        random_sum(3, 6, 1),
        random_sum(3, 6, 2),
        random_sum(3, 6, 3),
    );
    assert_same_operator(&(&(&a * &b) * &d), &(&a * &(&b * &d)));
    assert_same_operator(&(&a * &(&b + &d)), &(&(&a * &b) + &(&a * &d)));
    assert_same_operator(&(&(&a + &b) * &d), &(&(&a * &d) + &(&b * &d)));
    let s = c(0.3, -1.2);
    assert_same_operator(&(&(&a * s) * &b), &(&(&a * &b) * s));
    assert_same_operator(&(&a * &(&b * s)), &(&(&a * &b) * s));
    let identity = word("III");
    assert_eq!(&identity * &a, a);
    assert_eq!(&a * &identity, a);
    let zero = CSum::new(3);
    assert!((&a * &zero).is_empty() && (&zero * &a).is_empty());
}

#[test]
fn products_keep_zeros_and_the_left_policy_without_truncating() {
    let mut a = PauliSum::<C, _>::with_policy(1, CoefficientThreshold { threshold: 10.0 });
    a += ("X", c(1.0, 0.0));
    a += ("Z", c(1.0, 0.0));
    a.preserve_key("X".into());
    let mut b = CSum::new(1);
    b += ("X", c(1.0, 0.0));
    b += ("Z", c(-1.0, 0.0));
    // (X + Z)(X - Z) = (I - I) + (ZX - XZ) = 0·I + 2i·Y.
    let mut product = &a * &b;
    assert_eq!(product.len(), 2);
    assert_eq!(product.get(&"I".into()), Some(c(0.0, 0.0)));
    assert_eq!(product.get(&"Y".into()), Some(c(0.0, 2.0)));
    assert_eq!(product.policy().threshold, 10.0);
    assert!(product.preserved_keys().contains(&"X".into()));
    product.truncate();
    assert!(product.is_empty());
}

#[test]
#[should_panic(expected = "product requires equal widths")]
fn products_reject_mismatched_widths() {
    let _ = &word("XI") * &word("X");
}

#[test]
fn owned_and_borrowed_operands_give_the_same_product() {
    let mut a = PauliSum::<C, _>::with_policy(3, CoefficientThreshold { threshold: 10.0 });
    for (key, coeff) in random_sum(3, 6, 4).iter() {
        a += (key, coeff);
    }
    let b = random_sum(3, 6, 5);
    let expected = &a * &b;
    assert_eq!(a.clone() * b.clone(), expected);
    assert_eq!(a.clone() * &b, expected);
    assert_eq!(&a * b.clone(), expected);
    assert_eq!((a * b).policy().threshold, 10.0);
}

#[test]
fn sum_mul_assign_matches_the_binary_product_and_keeps_left_state() {
    let mut a = PauliSum::<C, _>::with_policy(3, CoefficientThreshold { threshold: 10.0 });
    for (key, coeff) in random_sum(3, 6, 6).iter() {
        a += (key, coeff);
    }
    a.preserve_key("XYZ".into());
    let b = random_sum(3, 6, 7);
    let expected = &a * &b;
    let mut assigned = a.clone();
    assigned *= &b;
    assert_eq!(assigned, expected);
    assert_eq!(assigned.policy().threshold, 10.0);
    assert!(assigned.preserved_keys().contains(&"XYZ".into()));
    let mut owned = a.clone();
    owned *= b.clone();
    assert_eq!(owned, expected);
    // X·Y = iZ
    let mut x = word("X");
    x *= &word("Y");
    assert_eq!(x.get(&"Z".into()), Some(c(0.0, 1.0)));
}

#[test]
fn sum_mul_assign_validates_width_before_mutating() {
    use std::panic::{AssertUnwindSafe, catch_unwind};
    let mut sum = word("XI");
    let original = sum.clone();
    let rhs = word("X");
    assert!(catch_unwind(AssertUnwindSafe(|| sum *= &rhs)).is_err());
    assert_eq!(sum, original);
}

#[test]
#[allow(clippy::op_ref)] // Exercise the borrowed-word operator explicitly.
fn single_qubit_word_products_match_dense_matrices_and_operator_forms() {
    for lhs in ["I", "X", "Y", "Z"] {
        for rhs in ["I", "X", "Y", "Z"] {
            let original = word(lhs);
            let key: PauliWord = rhs.into();
            let mut product = original.clone();
            product.mul_word_assign(&key);
            assert_matrix_eq(
                &dense(&product),
                &matmul(&dense(&original), &dense(&word(rhs))),
            );
            let mut assigned = original.clone();
            assigned *= key;
            assert_eq!(assigned, product);
            assigned = original.clone();
            assigned *= &key;
            assert_eq!(assigned, product);
            assert_eq!(original.clone() * key, product);
            assert_eq!(original * &key, product);
        }
    }
}

#[test]
fn multiqubit_word_products_match_dense_matrices_and_square_to_identity() {
    for seed in 1..=8 {
        let original = random_sum(3, 16, seed);
        let mut product = original.clone();
        let rhs: PauliWord = "XYZ".into();
        product *= rhs;
        assert_eq!(product.len(), original.len());
        assert_matrix_eq(
            &dense(&product),
            &matmul(&dense(&original), &dense(&word("XYZ"))),
        );
        product *= rhs;
        assert_eq!(product, original);
    }
}

#[test]
fn word_products_preserve_zeros_policy_and_preserved_keys() {
    let mut sum = PauliSum::<C, _>::with_capacity(1, CoefficientThreshold { threshold: 10.0 }, 8);
    sum += ("X", c(0.0, 0.0));
    sum += ("Z", c(1.0, 2.0));
    sum.preserve_key("X".into());
    let capacity = sum.capacity();
    let preserved = sum.preserved_keys().clone();
    sum *= PauliWord::from("Y");
    assert_eq!(sum.len(), 2);
    assert_eq!(sum.get(&"Z".into()), Some(c(0.0, 0.0)));
    assert_eq!(sum.get(&"X".into()), Some(c(2.0, -1.0)));
    assert_eq!(sum.policy().threshold, 10.0);
    assert_eq!(sum.preserved_keys(), &preserved);
    assert_eq!(sum.capacity(), capacity);
}

#[test]
fn word_products_validate_width_before_mutating_even_empty_sums() {
    use std::panic::{AssertUnwindSafe, catch_unwind};
    for mut sum in [word("XI"), CSum::new(2)] {
        let original = sum.clone();
        for rhs in ["X", "III"] {
            let result = catch_unwind(AssertUnwindSafe(|| sum.mul_word_assign(&rhs.into())));
            assert!(result.is_err());
            assert_eq!(sum, original);
        }
    }
    let mut empty = CSum::new(2);
    empty *= PauliWord::from("XY");
    assert!(empty.is_empty());
    let mut zero_width = word("");
    zero_width *= PauliWord::from("");
    assert_eq!(zero_width, word(""));
}

#[test]
fn word_products_support_wide_words_and_both_rekey_modes() {
    use ppvm_pauli_sum_2::{HashMapStore, NoPolicy, Sum};
    fn check<const MOVED: bool>() {
        type W = PauliWord<[u64; 2]>;
        let mut sum = Sum::<HashMapStore<W, C, MOVED>>::with_capacity(65, NoPolicy, 4);
        let mut lhs = "I".repeat(65);
        lhs.replace_range(0..1, "X");
        lhs.replace_range(64..65, "X");
        let mut rhs = "I".repeat(65);
        rhs.replace_range(0..1, "Y");
        rhs.replace_range(64..65, "Y");
        let mut expected = "I".repeat(65);
        expected.replace_range(0..1, "Z");
        expected.replace_range(64..65, "Z");
        sum += (lhs.as_str(), c(1.0, 0.0));
        let original = sum.clone();
        let rhs = W::from(rhs.as_str());
        sum *= rhs;
        assert_eq!(sum.get(&W::from(expected.as_str())), Some(c(-1.0, 0.0)));
        sum *= rhs;
        assert_eq!(sum, original);
    }
    check::<false>();
    check::<true>();
}
