// SPDX-FileCopyrightText: 2026 The PPVM Authors
// SPDX-License-Identifier: Apache-2.0

use std::panic::{AssertUnwindSafe, catch_unwind};

use ppvm_pauli_sum_2::{CoefficientThreshold, PauliSum, PauliWord, RekeyProducer};
use ppvm_traits_2::{TermProducer, TermSink};

#[test]
fn rekey_accepts_non_send_and_non_sync_captures() {
    let mut sum = PauliSum::<f64>::from_terms(1, [("X".into(), 2.0)]);
    let target = std::rc::Rc::new(PauliWord::from("Z"));

    sum.apply(RekeyProducer::new(move |_: &PauliWord, coeff: &f64| {
        (*target, *coeff)
    }));

    assert_eq!(sum.get(&"Z".into()), Some(2.0));
}

#[test]
fn rekey_replaces_support_without_reducing_or_truncating() {
    let mut sum = PauliSum::from_terms_with_policy(
        1,
        CoefficientThreshold { threshold: 1.0 },
        [("X".into(), 2.0), ("Y".into(), -2.0), ("Z".into(), 0.25)],
    )
    .preserving(["X".into()]);

    sum.apply(RekeyProducer::new(|key: &PauliWord, coeff: &f64| {
        let key = if *key == PauliWord::from("Z") {
            *key
        } else {
            "I".into()
        };
        (key, *coeff)
    }));

    assert_eq!(sum.len(), 2);
    assert_eq!(sum.get(&"I".into()), Some(0.0));
    assert_eq!(sum.get(&"Z".into()), Some(0.25));
    assert!(sum.preserved_keys().contains(&"X".into()));
    assert_eq!(sum.policy().threshold, 1.0);

    sum.truncate();
    assert!(sum.is_empty());
}

struct BranchOrDrop;

impl TermProducer<PauliWord, f64> for BranchOrDrop {
    fn produce<S: TermSink<PauliWord, f64>>(&self, key: &PauliWord, coeff: &f64, sink: &mut S) {
        if *key == PauliWord::from("X") {
            sink.push("Y".into(), *coeff);
            sink.push("Z".into(), coeff / 2.0);
            sink.push("I".into(), 0.0);
        } else if *key == PauliWord::from("Y") {
            sink.push("Z".into(), *coeff);
        }
    }
}

#[test]
fn branching_reads_only_original_terms_and_can_drop_inputs() {
    let mut sum = PauliSum::<f64>::from_terms(
        1,
        [("X".into(), 2.0), ("Y".into(), 3.0), ("Z".into(), 10.0)],
    );

    sum.apply(BranchOrDrop);

    assert_eq!(sum.len(), 3);
    assert_eq!(sum.get(&"Y".into()), Some(2.0));
    assert_eq!(sum.get(&"Z".into()), Some(4.0));
    assert_eq!(sum.get(&"I".into()), Some(0.0));

    sum.reduce();
    assert_eq!(sum.len(), 2);
}

#[test]
fn dropping_all_terms_and_applying_to_empty_preserves_width() {
    let mut sum = PauliSum::<f64>::from_terms(1, [("Z".into(), 1.0)]);
    sum.apply(BranchOrDrop);
    assert!(sum.is_empty());

    sum.apply(RekeyProducer::new(|_: &PauliWord, _: &f64| {
        panic!("an empty sum has no inputs")
    }));
    assert!(sum.is_empty());
    assert_eq!(sum.n_sites(), 1);
}

struct WrongWidth;

impl TermProducer<PauliWord, f64> for WrongWidth {
    fn produce<S: TermSink<PauliWord, f64>>(&self, _: &PauliWord, _: &f64, sink: &mut S) {
        sink.push("Y".into(), 5.0);
        sink.push("XX".into(), 1.0);
    }
}

#[test]
fn invalid_output_leaves_input_intact_and_discards_partial_outputs() {
    let mut sum = PauliSum::<f64>::from_terms(1, [("X".into(), 2.0)]);
    assert!(catch_unwind(AssertUnwindSafe(|| sum.apply(WrongWidth))).is_err());
    assert_eq!(sum.len(), 1);
    assert_eq!(sum.get(&"X".into()), Some(2.0));

    sum.apply(RekeyProducer::new(|_: &PauliWord, coeff: &f64| {
        ("Z".into(), *coeff)
    }));
    assert_eq!(sum.len(), 1);
    assert_eq!(sum.get(&"Z".into()), Some(2.0));
}
