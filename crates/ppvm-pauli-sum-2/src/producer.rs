// SPDX-FileCopyrightText: 2026 The PPVM Authors
// SPDX-License-Identifier: Apache-2.0

use ppvm_traits_2::{TermProducer, TermSink, Word};

use crate::{ApplyProducer, Sum};

/// Produce one output term per input using a closure.
/// Unlike `RekeyBijective`, this permits collisions: `Sum::apply` sums them.
pub struct RekeyProducer<F> {
    transform: F,
}

impl<F> RekeyProducer<F> {
    /// Wrap a closure `Fn(&K, &C) -> (K, C)`.
    pub fn new(transform: F) -> Self {
        Self { transform }
    }
}

impl<K, C, F> TermProducer<K, C> for RekeyProducer<F>
where
    F: Fn(&K, &C) -> (K, C) + Send + Sync,
{
    #[inline(always)]
    fn produce<S: TermSink<K, C>>(&self, key: &K, coeff: &C, sink: &mut S) {
        let (key, coeff) = (self.transform)(key, coeff);
        sink.push(key, coeff);
    }
}

impl<S: ApplyProducer, P> Sum<S, P>
where
    S::Key: Word,
{
    /// Replace terms with the producer's outputs, accumulating collisions.
    /// No reduction or truncation occurs; policy and preserved keys stay fixed.
    /// Panics before replacing terms if a produced word has the wrong width.
    pub fn apply(&mut self, producer: impl TermProducer<S::Key, S::Coeff>) {
        let producer = WidthCheckedProducer {
            producer,
            n_sites: self.n_sites(),
        };
        self.storage.apply_producer(producer);
    }
}

struct WidthCheckedProducer<T> {
    producer: T,
    n_sites: usize,
}

impl<K: Word, C, T: TermProducer<K, C>> TermProducer<K, C> for WidthCheckedProducer<T> {
    #[inline(always)]
    fn produce<S: TermSink<K, C>>(&self, key: &K, coeff: &C, sink: &mut S) {
        let mut sink = WidthCheckedSink {
            sink,
            n_sites: self.n_sites,
        };
        self.producer.produce(key, coeff, &mut sink);
    }
}

struct WidthCheckedSink<'a, S> {
    sink: &'a mut S,
    n_sites: usize,
}

impl<K: Word, C, S: TermSink<K, C>> TermSink<K, C> for WidthCheckedSink<'_, S> {
    #[inline(always)]
    fn push(&mut self, key: K, coeff: C) {
        assert_eq!(
            key.n_sites(),
            self.n_sites,
            "term width must match sum width"
        );
        self.sink.push(key, coeff);
    }
}
