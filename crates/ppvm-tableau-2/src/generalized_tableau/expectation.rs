// SPDX-FileCopyrightText: 2026 The PPVM Authors
// SPDX-License-Identifier: Apache-2.0

//! Pauli expectation values `⟨ψ|P|ψ⟩ = ⟨χ|C⁻¹ P C|χ⟩`, without changing the state.

use ppvm_traits_2::loss::LossInfo;
use ppvm_traits_2::{Pauli, PauliBits};

use super::GeneralizedTableau;
use crate::VirtualState;

impl<V: VirtualState> GeneralizedTableau<V> {
    /// `⟨ψ|P|ψ⟩` for the word `P` on all qubits. The state is unchanged.
    ///
    /// **Loss.** A lost qubit is outside the computational subspace, and each
    /// site of `P` is an operator on the live levels: `I` is the projector onto
    /// them, not the full identity. So `⟨P⟩ = 0` if any qubit is lost, even
    /// where `P` is `I`. A lossy word extends this site by site: an `L` site
    /// projects onto the lost level, so it gives `1` on a lost qubit and `0` on
    /// a live one. Averaged over trajectories, this matches a lossy
    /// `PauliSum`. To ignore qubit `q`, add the words with `I` and `L` at `q`.
    ///
    /// **Leakage.** A leaked qubit counts as the bit it is pinned to, as in
    /// readout: `Z` gives `±1` and `X` or `Y` give `0`. So averages of
    /// [`measure`](ppvm_traits_2::Measure::measure) outcomes converge to `⟨P⟩`.
    ///
    /// Panics if `word` does not have one site per qubit.
    pub fn expectation<W: PauliBits + LossInfo>(&self, word: &W) -> f64 {
        let n = self.num_qubits();
        assert_eq!(word.n_sites(), n, "word must have one site per qubit");
        if (0..n).any(|q| word.is_lost(q) != self.is_lost(q)) {
            return 0.0;
        }
        let paulis = (0..n).filter(|&q| !self.is_lost(q)).filter_map(|q| {
            match (word.x_bit(q), word.z_bit(q)) {
                (false, false) => None,
                (true, false) => Some((q, Pauli::X)),
                (false, true) => Some((q, Pauli::Z)),
                (true, true) => Some((q, Pauli::Y)),
            }
        });
        let o = self.tableau.pauli_product(paulis);
        let [w0, w1] = self.state.pauli_weights(o.row());
        (w0 - w1) / (w0 + w1)
    }
}

#[cfg(test)]
mod tests {
    use ppvm_lossy_pauli_word_2::LossyPauliWord;
    use ppvm_pauli_word_2::PauliWord;
    use ppvm_traits_2::{Clifford, LeakageChannel, LossChannel, Measure, RotationOne};

    use super::*;
    use crate::{ActiveDormant, DenseState};

    type Sim = GeneralizedTableau<ActiveDormant<DenseState>>;

    fn plain(word: &str) -> PauliWord {
        PauliWord::from(word)
    }

    fn lossy(word: &str) -> LossyPauliWord {
        LossyPauliWord::from(word)
    }

    /// Average of `∏ (−1)^{m_q}` over `support`, measured on `shots` forks.
    fn sampled_parity(s: &Sim, support: &[usize], shots: u64) -> f64 {
        let total: f64 = (0..shots)
            .map(|seed| {
                let mut f = s.fork(Some(seed));
                let odd = support
                    .iter()
                    .fold(false, |odd, &q| odd ^ f.measure(q).unwrap());
                if odd { -1.0 } else { 1.0 }
            })
            .sum();
        total / shots as f64
    }

    /// A plain word vanishes once any qubit is lost, even as `I` on it. A lossy
    /// word needs `L` exactly on the lost qubits and reads the live ones.
    #[test]
    fn lost_qubits_are_outside_the_computational_subspace() {
        let mut s = Sim::new_with_seed(3, 0);
        s.x(1);
        s.h(2);
        assert_eq!(s.expectation(&plain("IZX")), -1.0);
        s.loss_channel(0, 1.0);
        for word in ["III", "IZX", "ZZX"] {
            assert_eq!(s.expectation(&plain(word)), 0.0, "{word}");
            assert_eq!(s.expectation(&lossy(word)), 0.0, "{word}");
        }
        for (word, expected) in [("LII", 1.0), ("LZX", -1.0), ("LZI", -1.0), ("LIZ", 0.0)] {
            assert!(
                (s.expectation(&lossy(word)) - expected).abs() < 1e-12,
                "{word}"
            );
        }
        assert_eq!(s.expectation(&lossy("LLI")), 0.0, "qubit 1 is live");
    }

    /// On an entangled non-Clifford state with a leaked qubit, sampled parities
    /// of every Z string converge to the expectation, and `X` or `Y` on the
    /// leaked qubit give 0.
    #[test]
    fn leaked_qubits_read_as_their_pinned_bit() {
        let shots = 20_000;
        for seed in 0..4 {
            let mut s = Sim::new_with_seed(3, seed);
            s.rx(0, 1.1);
            s.rx(2, 0.7);
            s.cx(0, 1);
            s.cx(2, 1);
            s.leakage_channel(1, 0.5, 0.5);
            assert!(s.is_leaked(1));
            for code in 1..8usize {
                let support: Vec<usize> = (0..3).filter(|q| code >> q & 1 == 1).collect();
                let word: String = (0..3)
                    .map(|q| if code >> q & 1 == 1 { 'Z' } else { 'I' })
                    .collect();
                let (exact, sampled) = (
                    s.expectation(&plain(&word)),
                    sampled_parity(&s, &support, shots),
                );
                // 5σ for a ±1 variable.
                let tolerance = 5.0 / (shots as f64).sqrt();
                assert!(
                    (exact - sampled).abs() < tolerance,
                    "seed {seed} {word}: exact {exact}, sampled {sampled}"
                );
            }
            for word in ["IXI", "IYI", "ZXZ", "XYX"] {
                assert!(s.expectation(&plain(word)).abs() < 1e-12, "{word}");
            }
        }
    }
}
