// SPDX-FileCopyrightText: 2026 The PPVM Authors
// SPDX-License-Identifier: Apache-2.0

use std::panic::{AssertUnwindSafe, catch_unwind};

use ppvm_pauli_sum_2::{
    CoefficientThreshold, HashMapStore, LossyPauliSum, PauliSum, PauliWord, Sum,
};

#[test]
fn extend_replaces_duplicates_and_preserves_zeros_and_metadata() {
    let mut sum =
        PauliSum::<f64, _>::with_capacity(1, CoefficientThreshold { threshold: 10.0 }, 16);
    sum += ("X", 2.0);
    sum += ("Z", 3.0);
    sum.preserve_key("X".into());
    let capacity = sum.capacity();
    sum.extend([
        ("X".into(), 4.0),
        ("Y".into(), 5.0),
        ("X".into(), 0.0),
        ("Y".into(), 1.0),
        ("I".into(), 0.0),
    ]);
    assert_eq!(sum.len(), 4);
    assert_eq!(sum.get(&"X".into()), Some(0.0));
    assert_eq!(sum.get(&"Y".into()), Some(1.0));
    assert_eq!(sum.get(&"Z".into()), Some(3.0));
    assert_eq!(sum.get(&"I".into()), Some(0.0));
    assert_eq!(sum.policy().threshold, 10.0);
    assert!(sum.preserved_keys().contains(&"X".into()));
    assert_eq!(sum.capacity(), capacity);
    let before = sum.clone();
    sum.extend([]);
    assert_eq!(sum, before);
    sum += ("Y", 2.0);
    assert_eq!(sum.get(&"Y".into()), Some(3.0));
}

#[test]
fn extend_rejects_invalid_width_without_inserting_the_invalid_term() {
    let mut sum = PauliSum::<f64>::new(1);
    let result = catch_unwind(AssertUnwindSafe(|| {
        sum.extend([("XX".into(), 1.0)]);
    }));
    assert!(result.is_err());
    assert!(sum.is_empty());
    let result = catch_unwind(AssertUnwindSafe(|| {
        sum.extend([("X".into(), 2.0), ("YY".into(), 3.0), ("Z".into(), 4.0)]);
    }));
    assert!(result.is_err());
    assert_eq!(sum.len(), 1);
    assert_eq!(sum.get(&"X".into()), Some(2.0));
}

#[test]
fn consuming_iteration_round_trips_both_storage_modes() {
    fn check<const MOVE: bool>() {
        type Store<const M: bool> = HashMapStore<PauliWord, f64, M>;
        let mut sum = Sum::<Store<MOVE>>::new(2);
        sum.extend([("XY".into(), 2.0), ("ZZ".into(), 0.0)]);
        let expected = sum.clone();
        let mut destination = Sum::<Store<MOVE>>::new(2);
        destination.extend(sum);
        assert_eq!(destination, expected);
        let mut iter = destination.into_iter();
        assert_eq!(iter.len(), 2);
        assert!(iter.next().is_some());
        assert_eq!(iter.len(), 1);
        assert!(iter.next().is_some());
        assert!(iter.next().is_none());
        assert!(iter.next().is_none());
        assert_eq!(Sum::<Store<MOVE>>::new(2).into_iter().count(), 0);
    }
    check::<false>();
    check::<true>();
}

#[test]
fn collections_support_lossy_and_zero_width_words() {
    let mut lossy = LossyPauliSum::<f64>::new(1);
    lossy.extend([("L".into(), 2.0), ("L".into(), 0.0)]);
    let terms: Vec<_> = lossy.into_iter().collect();
    assert_eq!(terms, vec![("L".into(), 0.0)]);
    let mut scalar = PauliSum::<f64>::new(0);
    scalar.extend([("".into(), 3.0)]);
    assert_eq!(
        scalar.into_iter().collect::<Vec<_>>(),
        vec![("".into(), 3.0)]
    );
}
