// SPDX-FileCopyrightText: 2026 The PPVM Authors
// SPDX-License-Identifier: Apache-2.0

use hashbrown::{HashTable, hash_table::Entry};

use ppvm_traits_2::{
    Accumulate, Coefficient, ImaginaryUnit, Indexable, KeyProduct, Multiply, Pair, Retain, Scale,
    Support, TermBatch, TermProducer, TermSink,
};

/// Allocation and reuse of sparse-sum storage.
pub trait StoreAlloc {
    /// Allocate storage for at least `capacity` terms.
    fn with_capacity(capacity: usize) -> Self;

    /// Total number of terms the primary storage can hold without reallocating.
    /// Excludes auxiliary tables and temporary buffers.
    fn capacity(&self) -> usize;

    /// Remove all terms while retaining allocated capacity.
    fn clear(&mut self);
}

/// Replace storage with its distributive right product, retaining exact zeros.
pub trait MultiplyInPlace: Support {
    /// Read both original operands before replacing the left operand.
    /// Implementations may reuse auxiliary storage; no reduction is performed.
    fn multiply_in_place(&mut self, other: &Self);
}

/// Replace each key with a unique new key, optionally changing its coefficient.
pub trait RekeyBijective: Support {
    /// The callback may update the coefficient in place and returns a replacement
    /// key, or `None` to retain the original. Distinct keys must map to distinct keys.
    /// Zero coefficients remain stored; callers must preserve word widths.
    fn rekey_bijective(
        &mut self,
        transform: impl FnMut(&Self::Key, &mut Self::Coeff) -> Option<Self::Key>,
    );

    /// Prefer keeping unchanged keys in their existing buckets. Backends may
    /// fall back to a full rekey when that is faster.
    fn rekey_bijective_partial(
        &mut self,
        transform: impl FnMut(&Self::Key, &mut Self::Coeff) -> Option<Self::Key>,
    ) {
        self.rekey_bijective(transform);
    }
}

/// Negate selected coefficients without moving keys or rebuilding storage.
/// A separate hot loop keeps Clifford `X`/`Y`/`Z` sign updates specialized.
pub trait SignFlipByKey: Support {
    /// Negate a coefficient exactly when `negate` returns true for its key.
    fn flip_sign_by_key(&mut self, negate: impl Fn(&Self::Key) -> bool);
}

/// Change coefficients without copying keys or generating terms.
pub trait UpdateCoefficients: Support {
    /// Visit each coefficient in place, preserving keys and explicit zeros.
    fn update_coefficients(&mut self, update: impl FnMut(&Self::Key, &mut Self::Coeff));
}

/// Update original coefficients, then accumulate generated terms.
pub trait BranchInPlace: Support {
    /// Visit each original term once; merge branches only after all visits finish.
    /// Collisions add coefficients, exact zeros remain stored, and widths must match.
    fn branch_in_place<I: IntoIterator<Item = (Self::Key, Self::Coeff)>>(
        &mut self,
        transform: impl FnMut(&Self::Key, &mut Self::Coeff) -> I,
    );
}

/// Replace support with the accumulated outputs of a term producer.
pub trait ApplyProducer: Support {
    /// Accumulate outputs from each original term once, then replace support.
    /// Preserve emitted zeros; do not reduce or truncate. A producer panic
    /// must leave the original support intact.
    fn apply_producer(&mut self, producer: impl TermProducer<Self::Key, Self::Coeff>);
}

/// Hash storage using structural key digests; zeros survive until [`Accumulate::reduce`].
/// Construction and cloning preallocate a second table for reuse during rekeys.
/// Rekeys clone coefficients by default. Set `PREFER_MOVED_REKEY` to `true` to
/// move expensive coefficients instead, bypassing partial rekeys.
#[derive(Debug)]
pub struct HashMapStore<K, C, const PREFER_MOVED_REKEY: bool = false> {
    terms: HashTable<(K, C)>,
    // Empty between operations; reused by swapping with `terms`.
    auxiliary: HashTable<(K, C)>,
    // Empty between operations; buffers partial rekeys or generated terms.
    buffer: Vec<(K, C)>,
}

impl<K, C, const PREFER_MOVED_REKEY: bool> HashMapStore<K, C, PREFER_MOVED_REKEY> {
    /// Build replacement terms in the spare table, then swap them into place.
    /// The original terms remain intact if building the replacement panics.
    #[inline(always)]
    fn rebuild(&mut self, build: impl FnOnce(&Self, &mut Self)) {
        let mut output = Self {
            terms: std::mem::take(&mut self.auxiliary),
            auxiliary: HashTable::new(),
            buffer: Vec::new(),
        };
        // A caught rekey panic can leave partial output in the spare table.
        output.terms.clear();
        build(self, &mut output);
        std::mem::swap(&mut self.terms, &mut output.terms);
        output.terms.clear();
        self.auxiliary = output.terms;
    }
}

impl<K, C, const PREFER_MOVED_REKEY: bool> IntoIterator for HashMapStore<K, C, PREFER_MOVED_REKEY> {
    type Item = (K, C);
    type IntoIter = hashbrown::hash_table::IntoIter<(K, C)>;

    fn into_iter(self) -> Self::IntoIter {
        self.terms.into_iter()
    }
}

impl<K: Clone, C: Clone, const PREFER_MOVED_REKEY: bool> Clone
    for HashMapStore<K, C, PREFER_MOVED_REKEY>
{
    fn clone(&self) -> Self {
        Self {
            terms: self.terms.clone(),
            auxiliary: HashTable::with_capacity(self.terms.capacity()),
            buffer: Vec::new(),
        }
    }
}

impl<K, C, const PREFER_MOVED_REKEY: bool> StoreAlloc for HashMapStore<K, C, PREFER_MOVED_REKEY> {
    fn capacity(&self) -> usize {
        self.terms.capacity()
    }

    fn with_capacity(capacity: usize) -> Self {
        Self {
            terms: HashTable::with_capacity(capacity),
            auxiliary: HashTable::with_capacity(capacity),
            buffer: Vec::new(),
        }
    }

    fn clear(&mut self) {
        self.terms.clear();
        self.auxiliary.clear();
        self.buffer.clear();
    }
}

impl<K, C, const PREFER_MOVED_REKEY: bool> Support for HashMapStore<K, C, PREFER_MOVED_REKEY>
where
    K: Indexable,
    C: Coefficient,
{
    type Key = K;
    type Coeff = C;

    #[inline]
    fn len(&self) -> usize {
        self.terms.len()
    }

    #[inline]
    fn get(&self, key: &K) -> Option<C> {
        self.terms
            .find(key.key_hash(), |(k, _)| k == key)
            .map(|(_, c)| c.clone())
    }

    fn iter(&self) -> impl Iterator<Item = (K, C)> {
        self.terms
            .iter()
            .map(|(key, coeff)| (key.clone(), coeff.clone()))
    }

    fn for_each_ref(&self, mut f: impl FnMut(&K, &C)) {
        self.terms.iter().for_each(|(key, coeff)| f(key, coeff));
    }
}

impl<K, C, const PREFER_MOVED_REKEY: bool> Accumulate for HashMapStore<K, C, PREFER_MOVED_REKEY>
where
    K: Indexable,
    C: Coefficient,
{
    fn accumulate_batch(&mut self, terms: &TermBatch<K, C>) {
        for (key, coeff) in terms.iter() {
            self.accumulate(key.clone(), coeff.clone());
        }
    }

    #[inline(always)]
    fn accumulate(&mut self, key: K, coeff: C) {
        match self
            .terms
            .entry(key.key_hash(), |(k, _)| *k == key, |(k, _)| k.key_hash())
        {
            Entry::Occupied(mut entry) => entry.get_mut().1 += &coeff,
            Entry::Vacant(entry) => {
                entry.insert((key, coeff));
            }
        }
    }

    fn reduce(&mut self) {
        self.terms.retain(|(_, coeff)| !coeff.is_zero());
    }
}

impl<K: Indexable, C: Coefficient, const PREFER_MOVED_REKEY: bool> ApplyProducer
    for HashMapStore<K, C, PREFER_MOVED_REKEY>
{
    fn apply_producer(&mut self, producer: impl TermProducer<K, C>) {
        self.rebuild(|input, output| {
            output
                .terms
                .reserve(input.terms.len(), |(key, _)| key.key_hash());
            for (key, coeff) in input.terms.iter() {
                producer.produce(key, coeff, output);
            }
        });
    }
}

impl<K: Indexable, C: Coefficient, const PREFER_MOVED_REKEY: bool> TermSink<K, C>
    for HashMapStore<K, C, PREFER_MOVED_REKEY>
{
    #[inline(always)]
    fn push(&mut self, key: K, coeff: C) {
        self.accumulate(key, coeff);
    }
}

impl<K, C, const PREFER_MOVED_REKEY: bool> Scale for HashMapStore<K, C, PREFER_MOVED_REKEY>
where
    K: Indexable,
    C: Coefficient,
{
    fn scale(&mut self, scalar: &C) {
        for (_, coeff) in self.terms.iter_mut() {
            *coeff *= scalar;
        }
    }
}

impl<K, C, const PREFER_MOVED_REKEY: bool> Pair for HashMapStore<K, C, PREFER_MOVED_REKEY>
where
    K: Indexable,
    C: Coefficient,
{
}

impl<K, C, const PREFER_MOVED_REKEY: bool> MultiplyInPlace
    for HashMapStore<K, C, PREFER_MOVED_REKEY>
where
    K: Indexable + KeyProduct,
    C: ImaginaryUnit,
{
    fn multiply_in_place(&mut self, other: &Self) {
        self.rebuild(|input, output| input.multiply_into(other, output));
    }
}

/// Absorbs each key product's phase into its coefficient, preserving exact zeros.
impl<K, C, const PREFER_MOVED_REKEY: bool> Multiply for HashMapStore<K, C, PREFER_MOVED_REKEY>
where
    K: Indexable + KeyProduct,
    C: ImaginaryUnit,
{
    fn multiply_into(&self, other: &Self, acc: &mut Self) {
        for (p, a) in self.terms.iter() {
            for (q, b) in other.terms.iter() {
                let (key, phase) = p.key_mul(q);
                let mut product = a.clone();
                product *= b;
                acc.accumulate(key, phase.apply(&product));
            }
        }
    }
}

impl<K: Indexable, C: Coefficient, const PREFER_MOVED_REKEY: bool> Retain<K, C>
    for HashMapStore<K, C, PREFER_MOVED_REKEY>
{
    fn retain(&mut self, keep: impl Fn(&K, &C) -> bool) {
        self.terms.retain(|(key, coeff)| keep(key, coeff));
    }
}

impl<K: Indexable, C: Coefficient, const PREFER_MOVED_REKEY: bool>
    HashMapStore<K, C, PREFER_MOVED_REKEY>
{
    #[inline(always)]
    fn insert_bijective(table: &mut HashTable<(K, C)>, key: K, coeff: C) {
        let hash = key.key_hash();
        debug_assert!(
            table.find(hash, |(k, _)| *k == key).is_none(),
            "rekey must preserve distinct keys"
        );
        // Safe unique insertion skips equality probes; hash collisions remain valid.
        table.insert_unique(hash, (key, coeff), |(k, _)| k.key_hash());
    }
}

impl<K: Indexable, C: Coefficient, const PREFER_MOVED_REKEY: bool> RekeyBijective
    for HashMapStore<K, C, PREFER_MOVED_REKEY>
{
    #[inline(always)]
    fn rekey_bijective(&mut self, mut transform: impl FnMut(&K, &mut C) -> Option<K>) {
        self.auxiliary.clear();
        self.auxiliary
            .reserve(self.terms.len(), |(key, _)| key.key_hash());
        if PREFER_MOVED_REKEY {
            // Transfer heap-backed coefficients without cloning their contents.
            for (key, mut coeff) in self.terms.drain() {
                let new_key = transform(&key, &mut coeff).unwrap_or(key);
                Self::insert_bijective(&mut self.auxiliary, new_key, coeff);
            }
        } else {
            // A read-only traversal is faster for small numeric coefficients.
            // Keep this as a for loop: an outlined iterator fold loses constant
            // gate indices and slows single-gate rekeys.
            for (key, coeff) in self.terms.iter() {
                let mut coeff = coeff.clone();
                let new_key = transform(key, &mut coeff).unwrap_or_else(|| key.clone());
                Self::insert_bijective(&mut self.auxiliary, new_key, coeff);
            }
            self.terms.clear();
        }
        std::mem::swap(&mut self.terms, &mut self.auxiliary);
    }

    #[inline(always)]
    fn rekey_bijective_partial(&mut self, mut transform: impl FnMut(&K, &mut C) -> Option<K>) {
        // Measured crossover based on table payload capacity, not live term count.
        const PARTIAL_REKEY_MAX_BYTES: usize = 4 * 1024 * 1024;
        // Keep unchanged buckets in small tables; stream large tables to the spare.
        // Stores configured to move bypass this path to avoid coefficient clones.
        if PREFER_MOVED_REKEY
            || self
                .terms
                .capacity()
                .saturating_mul(std::mem::size_of::<(K, C)>())
                > PARTIAL_REKEY_MAX_BYTES
        {
            self.rekey_bijective(transform);
            return;
        }
        let mut moved = std::mem::take(&mut self.buffer);
        let term_count = self.terms.len();
        // Unchanged keys stay in place; only changed keys move to new buckets.
        self.terms
            .retain(|(key, coeff)| match transform(key, coeff) {
                None => true,
                Some(new_key) if new_key == *key => {
                    // Equal keys have the same hash. Preserve replacement metadata
                    // without moving the bucket or cloning its coefficient.
                    *key = new_key;
                    true
                }
                Some(new_key) => {
                    if moved.is_empty() {
                        // At most one move per original term; reserve once, but
                        // allocate nothing when every key stays in place.
                        moved.reserve(term_count);
                    }
                    moved.push((new_key, coeff.clone()));
                    false
                }
            });
        // Bijectivity: a changed key cannot land on a key that stayed in place.
        for (key, coeff) in moved.drain(..) {
            Self::insert_bijective(&mut self.terms, key, coeff);
        }
        self.buffer = moved;
    }
}

impl<K: Indexable, C: Coefficient, const PREFER_MOVED_REKEY: bool> SignFlipByKey
    for HashMapStore<K, C, PREFER_MOVED_REKEY>
{
    fn flip_sign_by_key(&mut self, negate: impl Fn(&K) -> bool) {
        for (key, coeff) in self.terms.iter_mut() {
            if negate(key) {
                coeff.mul_sign_assign(-1);
            }
        }
    }
}

impl<K: Indexable, C: Coefficient, const PREFER_MOVED_REKEY: bool> UpdateCoefficients
    for HashMapStore<K, C, PREFER_MOVED_REKEY>
{
    #[inline(always)]
    fn update_coefficients(&mut self, mut update: impl FnMut(&K, &mut C)) {
        for (key, coeff) in self.terms.iter_mut() {
            update(key, coeff);
        }
    }
}

impl<K: Indexable, C: Coefficient, const PREFER_MOVED_REKEY: bool> BranchInPlace
    for HashMapStore<K, C, PREFER_MOVED_REKEY>
{
    #[inline]
    fn branch_in_place<I: IntoIterator<Item = (K, C)>>(
        &mut self,
        mut transform: impl FnMut(&K, &mut C) -> I,
    ) {
        let mut branches = std::mem::take(&mut self.buffer);
        for (key, coeff) in self.terms.iter_mut() {
            for branch in transform(key, coeff) {
                branches.push(branch);
            }
        }
        for (key, coeff) in branches.drain(..) {
            self.accumulate(key, coeff);
        }
        self.buffer = branches;
    }
}

#[cfg(test)]
mod tests;
