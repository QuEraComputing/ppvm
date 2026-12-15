// SPDX-FileCopyrightText: 2026 The PPVM Authors
// SPDX-License-Identifier: Apache-2.0

use num::Complex;
use ppvm_lossy_pauli_word_2::LossyPauliWord;
use ppvm_pauli_word_2::PauliWord;
use ppvm_traits_2::{KeyBatch, TermSink, Word};

use super::*;
use crate::RekeyProducer;

type Store = HashMapStore<PauliWord, f64>;

#[test]
fn rebuild_discards_outputs_left_by_a_panicking_rekey() {
    use std::panic::{AssertUnwindSafe, catch_unwind};

    for multiply in [false, true] {
        let mut store = HashMapStore::<PauliWord, Complex<f64>>::with_capacity(2);
        store.accumulate("X".into(), Complex::new(1.0, 0.0));
        store.accumulate("Z".into(), Complex::new(2.0, 0.0));
        let mut visited = 0;
        let result = catch_unwind(AssertUnwindSafe(|| {
            store.rekey_bijective(|_, _| {
                visited += 1;
                assert!(visited < 2, "stop after the first output");
                None
            });
        }));
        assert!(result.is_err());

        if multiply {
            let mut identity = HashMapStore::with_capacity(1);
            identity.accumulate("I".into(), Complex::new(1.0, 0.0));
            store.multiply_in_place(&identity);
        } else {
            store.apply_producer(RekeyProducer::new(
                |key: &PauliWord, coeff: &Complex<f64>| (*key, *coeff),
            ));
        }
        assert_eq!(store.len(), 2);
        assert_eq!(store.get(&"X".into()), Some(Complex::new(1.0, 0.0)));
        assert_eq!(store.get(&"Z".into()), Some(Complex::new(2.0, 0.0)));
        assert!(store.auxiliary.is_empty());
    }
}

#[test]
fn producers_reuse_the_spare_table() {
    fn check<const MOVE: bool>() {
        let mut store = HashMapStore::<PauliWord, f64, MOVE>::with_capacity(4);
        store.accumulate("X".into(), 1.0);
        let identity = |key: &PauliWord, coeff: &f64| (*key, *coeff);
        let capacities = (store.terms.capacity(), store.auxiliary.capacity());
        for _ in 0..2 {
            store.apply_producer(RekeyProducer::new(identity));
            assert_eq!(
                (store.terms.capacity(), store.auxiliary.capacity()),
                capacities
            );
            assert!(store.auxiliary.is_empty());
            assert_eq!(store.buffer.capacity(), 0);
        }
        assert_eq!(store.get(&"X".into()), Some(1.0));
    }
    check::<false>();
    check::<true>();
}

#[test]
fn rekey_ownership_is_selected_by_storage() {
    use std::sync::{
        Arc,
        atomic::{AtomicUsize, Ordering},
    };

    struct Key(u8, Arc<AtomicUsize>);
    impl Clone for Key {
        fn clone(&self) -> Self {
            self.1.fetch_add(1, Ordering::Relaxed);
            Self(self.0, self.1.clone())
        }
    }
    impl PartialEq for Key {
        fn eq(&self, other: &Self) -> bool {
            self.0 == other.0
        }
    }
    impl Eq for Key {}
    impl std::hash::Hash for Key {
        fn hash<H: std::hash::Hasher>(&self, state: &mut H) {
            state.write_u64(self.key_hash());
        }
    }
    impl Indexable for Key {
        fn key_hash(&self) -> u64 {
            self.0.into()
        }
    }

    fn check<const MOVE: bool>() {
        let clones = Arc::new(AtomicUsize::new(0));
        // The same coefficient type supports either storage policy.
        let mut store = HashMapStore::<Key, f64, MOVE>::with_capacity(3);
        for id in 0..3 {
            store.accumulate(Key(id, clones.clone()), f64::from(id));
        }
        store.rekey_bijective(|_, coeff| {
            *coeff *= 2.0;
            None
        });
        assert_eq!(clones.load(Ordering::Relaxed), if MOVE { 0 } else { 3 });
        store.rekey_bijective_partial(|key, _| Some(Key((key.0 + 1) % 3, clones.clone())));
        assert_eq!(store.len(), 3);
        for id in 0..3 {
            assert_eq!(
                store.get(&Key((id + 1) % 3, clones.clone())),
                Some(f64::from(id) * 2.0)
            );
        }
        // Moving storage falls back to the full pass, without allocating a buffer.
        assert_eq!(store.buffer.capacity() == 0, MOVE);
        assert!(store.auxiliary.is_empty());
    }
    check::<false>();
    check::<true>();
}

#[test]
fn repeated_rekeys_preserve_zeros_and_reuse_storage() {
    // Exercise both partial rekeys and their large-table fallback.
    for capacity in [8, 131_072] {
        let mut store = Store::with_capacity(capacity);
        for (word, coeff) in [("I", 3.0), ("X", 0.0), ("Z", 2.0)] {
            store.accumulate(word.into(), coeff);
        }
        let x = PauliWord::from("X");
        let z = PauliWord::from("Z");
        let swap = |key: &PauliWord, _: &mut f64| {
            if *key == x {
                Some(z)
            } else if *key == z {
                Some(x)
            } else {
                None
            }
        };
        let capacities = (store.terms.capacity(), store.auxiliary.capacity());
        assert_eq!(store.capacity(), capacities.0);
        assert!(capacities.0 >= capacity && capacities.1 >= capacity);
        store.rekey_bijective_partial(|_, _| None);
        assert_eq!(store.buffer.capacity(), 0);
        for pass in 0..4 {
            if pass % 2 == 0 {
                store.rekey_bijective_partial(swap);
            } else {
                store.rekey_bijective(swap);
            }
        }
        assert_eq!(store.len(), 3);
        assert_eq!(store.get(&x), Some(0.0));
        assert_eq!(store.get(&z), Some(2.0));
        assert_eq!(store.get(&"I".into()), Some(3.0));
        assert!(store.auxiliary.is_empty());
        assert_eq!(store.capacity(), store.terms.capacity());
        assert_eq!(
            (store.auxiliary.capacity(), store.terms.capacity()),
            capacities
        );

        let mut cloned = store.clone();
        assert_eq!(cloned.auxiliary.capacity(), cloned.terms.capacity());
        cloned.rekey_bijective(swap);
        assert_eq!(cloned.get(&x), Some(2.0));
        assert_eq!(store.get(&x), Some(0.0));
        store.clear();
        store.accumulate(x, 4.0);
        store.rekey_bijective(swap);
        assert_eq!(store.len(), 1);
        assert_eq!(store.get(&z), Some(4.0));
    }
}

#[test]
fn accumulation_preserves_zero_terms_until_reduce() {
    let x = PauliWord::from("X");
    let z = PauliWord::from("Z");
    let mut store = Store::with_capacity(2);
    let mut terms = TermBatch::new();
    terms.push(x, 2.0);
    terms.push(x, -2.0);
    terms.push(z, 0.0);
    store.accumulate_batch(&terms);

    assert_eq!(store.len(), 2);
    assert_eq!(store.get(&x), Some(0.0));
    assert_eq!(store.get(&z), Some(0.0));

    terms.clear();
    terms.push(x, 3.0);
    store.accumulate_batch(&terms);
    store.accumulate(x, -1.0);
    store.reduce();
    assert_eq!(store.len(), 1);
    assert_eq!(store.get(&x), Some(2.0));
    assert_eq!(store.get(&z), None);
}

#[test]
fn scaling_and_retaining_do_not_implicitly_reduce() {
    let mut store = Store::with_capacity(3);
    for (word, coeff) in [("II", 1.0), ("XI", 2.0), ("XY", 3.0)] {
        store.accumulate(word.into(), coeff);
    }
    store.scale(&2.0);
    store.retain(|key, coeff| key.weight() <= 1 && *coeff >= 4.0);
    assert_eq!(store.len(), 1);
    assert_eq!(store.get(&"XI".into()), Some(4.0));

    store.scale(&0.0);
    assert_eq!(store.get(&"XI".into()), Some(0.0));
    store.reduce();
    assert!(store.is_empty());
}

#[test]
fn branching_merges_many_branches_per_term_after_all_visits() {
    let mut store = Store::with_capacity(4);
    for (word, coeff) in [("X", 1.0), ("Y", 2.0), ("Z", 3.0)] {
        store.accumulate(word.into(), coeff);
    }
    let (x, y) = (PauliWord::from("X"), PauliWord::from("Y"));
    let mut visits = 0;
    store.branch_in_place(|key, coeff| {
        visits += 1;
        *coeff *= 10.0;
        if *key == x {
            // Two branches: one new key, one colliding with an original key.
            vec![("I".into(), 0.5), ("Z".into(), 4.0)]
        } else if *key == y {
            // Cancels X's new branch; the exact zero stays stored.
            vec![("I".into(), -0.5)]
        } else {
            vec![]
        }
    });
    // Only originals are visited, and Z is scaled before X's branch lands:
    // merging early would give (3 + 4) * 10 = 70.
    assert_eq!(visits, 3);
    assert_eq!(store.len(), 4);
    for (word, coeff) in [("I", 0.0), ("X", 10.0), ("Y", 20.0), ("Z", 34.0)] {
        assert_eq!(store.get(&word.into()), Some(coeff), "{word}");
    }
    assert!(store.buffer.is_empty());
}

#[test]
fn complex_pairings_preserve_operand_order() {
    let x = PauliWord::from("X");
    let mut left = HashMapStore::<PauliWord, Complex<f64>>::with_capacity(2);
    left.accumulate(x, Complex::new(1.0, 2.0));
    left.accumulate(PauliWord::from("Z"), Complex::new(5.0, 0.0));
    let mut right = HashMapStore::with_capacity(1);
    right.accumulate(x, Complex::new(3.0, 4.0));

    assert_eq!(left.overlap(&right), Complex::new(-5.0, 10.0));
    assert_eq!(right.overlap(&left), Complex::new(-5.0, 10.0));
    assert_eq!(left.hermitian_overlap(&right), Complex::new(11.0, -2.0));
    assert_eq!(right.hermitian_overlap(&left), Complex::new(11.0, 2.0));

    let empty = HashMapStore::with_capacity(0);
    assert_eq!(left.overlap(&empty), Complex::new(0.0, 0.0));
    assert_eq!(empty.hermitian_overlap(&left), Complex::new(0.0, 0.0));
}

#[test]
fn support_iteration_and_batch_probes_agree() {
    let x = PauliWord::from("X");
    let z = PauliWord::from("Z");
    let mut store = Store::with_capacity(2);
    store.accumulate(x, 2.0);
    store.accumulate(z, 0.0);

    let mut visited = Vec::new();
    store.for_each_ref(|key, coeff| visited.push((*key, *coeff)));
    assert_eq!(visited, store.iter().collect::<Vec<_>>());

    let mut keys = KeyBatch::new();
    keys.push(z);
    keys.push(PauliWord::from("I"));
    keys.push(x);
    keys.fill_hashes();
    let mut values = [None; 3];
    store.probe_batch(&keys, &mut values);
    assert_eq!(values, [Some(0.0), None, Some(2.0)]);
}

#[test]
fn lossy_words_keep_distinct_support() {
    let mut store = HashMapStore::<LossyPauliWord, f64>::with_capacity(2);
    store.accumulate("LI".into(), 2.0);
    store.accumulate("II".into(), 3.0);
    store.accumulate("LI".into(), -1.0);
    assert_eq!(store.len(), 2);
    assert_eq!(store.get(&"LI".into()), Some(1.0));
    store.retain(|key, _| key.loss_weight() == 0);
    assert_eq!(store.len(), 1);
    assert_eq!(store.get(&"II".into()), Some(3.0));
}

#[test]
fn clone_and_clear_keep_storage_independent() {
    let x = PauliWord::from("X");
    let mut store = Store::with_capacity(8);
    store.accumulate(x, 2.0);
    let capacity = store.terms.capacity();

    let mut cloned = store.clone();
    assert_eq!(cloned.get(&x), Some(2.0));
    cloned.accumulate(x, 1.0);
    assert_eq!(store.get(&x), Some(2.0));

    store.clear();
    assert!(store.is_empty());
    assert_eq!(store.terms.capacity(), capacity);
    assert_eq!(cloned.get(&x), Some(3.0));
    store.accumulate(x, 4.0);
    assert_eq!(store.get(&x), Some(4.0));
}

#[test]
fn hash_collisions_do_not_merge_distinct_keys() {
    #[derive(Clone, PartialEq, Eq)]
    struct Key(u8);

    impl std::hash::Hash for Key {
        fn hash<H: std::hash::Hasher>(&self, state: &mut H) {
            state.write_u64(self.key_hash());
        }
    }

    impl Indexable for Key {
        fn key_hash(&self) -> u64 {
            0
        }
    }

    let mut store = HashMapStore::<_, _>::with_capacity(2);
    store.accumulate(Key(0), 1.0);
    store.accumulate(Key(1), 2.0);
    let mut batch = TermBatch::new();
    batch.push(Key(0), 3.0);
    batch.push(Key(2), 5.0);
    store.accumulate_batch(&batch);
    assert_eq!(store.len(), 3);
    assert_eq!(store.get(&Key(0)), Some(4.0));
    assert_eq!(store.get(&Key(1)), Some(2.0));
    assert_eq!(store.get(&Key(2)), Some(5.0));

    store.rekey_bijective(|key, _| Some(Key((key.0 + 1) % 3)));
    assert_eq!(store.len(), 3);
    assert_eq!(store.get(&Key(0)), Some(5.0));
    assert_eq!(store.get(&Key(1)), Some(4.0));
    assert_eq!(store.get(&Key(2)), Some(2.0));
    store.rekey_bijective_partial(|key, _| Some(Key((key.0 + 2) % 3)));
    assert_eq!(store.len(), 3);
    assert_eq!(store.get(&Key(0)), Some(4.0));
    assert_eq!(store.get(&Key(1)), Some(2.0));
    assert_eq!(store.get(&Key(2)), Some(5.0));
}

#[test]
fn partial_rekey_preserves_metadata_of_equal_replacement_keys() {
    #[derive(Clone)]
    struct Key {
        id: u8,
        revision: u8,
    }
    impl PartialEq for Key {
        fn eq(&self, other: &Self) -> bool {
            self.id == other.id
        }
    }
    impl Eq for Key {}
    impl std::hash::Hash for Key {
        fn hash<H: std::hash::Hasher>(&self, state: &mut H) {
            state.write_u64(self.key_hash());
        }
    }
    impl Indexable for Key {
        fn key_hash(&self) -> u64 {
            self.id.into()
        }
    }
    let mut store = HashMapStore::<_, _>::with_capacity(4);
    for id in 0..4 {
        store.accumulate(Key { id, revision: 0 }, id as f64);
    }
    store.rekey_bijective_partial(|key, _| {
        Some(Key {
            id: key.id,
            revision: 1,
        })
    });
    assert_eq!(store.len(), 4);
    assert_eq!(store.buffer.capacity(), 0);
    for (key, coeff) in store.iter() {
        assert_eq!(key.revision, 1);
        assert_eq!(coeff, key.id as f64);
    }
}

#[test]
fn direct_rekey_matches_word_conjugation() {
    use crate::PauliSum;
    use ppvm_phased_pauli_word_2::Phased;
    use ppvm_traits_2::{Clifford, CliffordBatch, Phase};

    // All 4-qubit words, so most gates leave some terms in place and move others.
    let words: Vec<(PauliWord, f64)> = (0..256)
        .map(|i| {
            let s: String = (0..4)
                .map(|q| ['I', 'X', 'Y', 'Z'][(i >> (2 * q)) & 3])
                .collect();
            (PauliWord::from(s.as_str()), i as f64 + 1.0)
        })
        .collect();
    type SumGate = fn(&mut PauliSum);
    type WordGate = fn(&mut Phased<PauliWord>);
    let gates: [(SumGate, WordGate); 4] = [
        (|s| s.h(1), |w| w.h(1)),
        (|s| s.s(1), |w| w.s(1)),
        (|s| s.cnot(2, 0), |w| w.cnot(2, 0)),
        (
            |s| s.s_many(&[0, 3]),
            |w| {
                w.s(0);
                w.s(3);
            },
        ),
    ];
    for (apply_sum, apply_word) in gates {
        let mut sum = PauliSum::from_terms(4, words.clone());
        apply_sum(&mut sum);
        assert_eq!(sum.len(), words.len());
        for (word, coeff) in words.as_slice() {
            let mut phased = Phased::new(*word);
            apply_word(&mut phased);
            let (key, phase) = phased.into_parts();
            let expected = if phase == Phase::Neg1 { -coeff } else { *coeff };
            assert_eq!(sum.get(&key), Some(expected));
        }
    }

    let original: PauliSum = PauliSum::from_terms(4, words.clone());
    let mut twice = original.clone();
    twice.h(2);
    twice.h(2);
    assert_eq!(twice, original);
}

#[test]
fn in_place_products_reuse_tables_in_both_storage_modes() {
    fn check<const MOVE: bool>() {
        let mut lhs = HashMapStore::<PauliWord, Complex<f64>, MOVE>::with_capacity(64);
        let mut rhs = HashMapStore::<PauliWord, Complex<f64>, MOVE>::with_capacity(2);
        lhs.accumulate("X".into(), Complex::new(1.0, 0.0));
        rhs.accumulate("I".into(), Complex::new(1.0, 0.0));
        rhs.accumulate("Z".into(), Complex::new(1.0, 0.0));
        let capacity = lhs.terms.capacity();
        for _ in 0..4 {
            let mut expected = HashMapStore::with_capacity(64);
            lhs.multiply_into(&rhs, &mut expected);
            lhs.multiply_in_place(&rhs);
            assert_eq!(lhs.len(), expected.len());
            for (key, coeff) in expected.iter() {
                assert_eq!(lhs.get(&key), Some(coeff));
            }
            assert_eq!(lhs.terms.capacity(), capacity);
            assert_eq!(lhs.auxiliary.capacity(), capacity);
            assert!(lhs.auxiliary.is_empty());
            assert!(lhs.buffer.is_empty());
        }
    }
    check::<false>();
    check::<true>();
}

#[test]
fn consuming_iteration_moves_non_clone_terms() {
    struct NonClone(u8);
    let mut store = HashMapStore::<NonClone, NonClone>::with_capacity(1);
    store
        .terms
        .insert_unique(1, (NonClone(1), NonClone(2)), |(key, _)| key.0 as u64);
    let (key, coeff) = store.into_iter().next().unwrap();
    assert_eq!((key.0, coeff.0), (1, 2));
}
