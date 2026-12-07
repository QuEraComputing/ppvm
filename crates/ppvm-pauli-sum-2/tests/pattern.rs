// SPDX-FileCopyrightText: 2026 The PPVM Authors
// SPDX-License-Identifier: Apache-2.0

use ppvm_pauli_sum_2::{
    LossyPauliSum, LossyPauliWord, Pattern, PatternParseError, PauliPattern, PauliSum, PauliWord,
    SiteSet,
};

#[test]
fn grammar_matching_and_display() {
    for (text, yes, no) in [
        ("Z3", "IIIZ", "IIZZ"),
        ("[XZ]{2}", "XZII", "XYII"),
        ("Z?{2}", "IZII", "IZZI"),
        ("_{2}Z2", "XYZI", "XYII"),
        ("X*Z2", "XXZI", "XYZI"),
        ("X*X0", "", "X"), // Greedy stars do not backtrack.
        ("X{0}Z0", "Z", "X"),
        ("I{2}Z2", "IIZ", "IXZ"),
    ] {
        let p = PauliPattern::parse(text).unwrap();
        if !yes.is_empty() {
            assert!(p.matches(&PauliWord::<u64>::from(yes)), "{text} / {yes}");
        }
        assert!(!p.matches(&PauliWord::<u64>::from(no)), "{text} / {no}");
        assert_eq!(PauliPattern::parse(p.to_string()).unwrap(), p);
    }
    assert_eq!(PauliPattern::from("Z?*"), PauliPattern::zero_state());
    assert!(
        PauliPattern::new([SiteSet::X], SiteSet::I | SiteSet::Z)
            .matches(&PauliWord::<u64>::from("XIZ"))
    );
    assert_eq!(SiteSet::NON_IDENTITY.iter().count(), 3);
}

#[test]
fn parser_reports_malformed_input() {
    for (text, error) in [
        ("Z", PatternParseError::ExpectedDecoration),
        ("[]*", PatternParseError::EmptyAlternation),
        ("[X", PatternParseError::UnclosedAlternation),
        ("[XL]*", PatternParseError::InvalidAlternation),
        ("Z{2", PatternParseError::UnclosedCount),
        ("Z{}", PatternParseError::ExpectedCount),
        ("Z{q}", PatternParseError::InvalidCountCharacter('q')),
        (
            "Z{999999999999999999999999999999}",
            PatternParseError::InvalidCount,
        ),
    ] {
        assert_eq!(PauliPattern::parse(text), Err(error), "{text}");
    }
}

#[test]
fn enumeration_agrees_with_matching_exhaustively() {
    use std::collections::BTreeSet;
    let all: Vec<_> = PauliPattern::parse("_{4}")
        .unwrap()
        .enumerate_matches::<u64>(4)
        .collect();
    assert_eq!(all.len(), 256);
    for text in [
        "",
        "Z?{2}",
        "[XZ]{4}",
        "Z3",
        "_{2}Z2",
        "Z0X?{2}",
        "Z?{1}X3",
        "X{0}Z0",
        "I{4}",
        "[IXYZ]{4}",
        "[I]{4}",
        "[IX]{2}",
        "[IYZ]{3}",
    ] {
        let p = PauliPattern::parse(text).unwrap();
        let expected: BTreeSet<_> = all
            .iter()
            .filter(|w| p.matches(*w))
            .map(ToString::to_string)
            .collect();
        let words: Vec<_> = p
            .enumerate_matches::<u64>(4)
            .map(|w| w.to_string())
            .collect();
        let actual: BTreeSet<_> = words.iter().cloned().collect();
        assert_eq!(actual.len(), words.len(), "duplicates: {text}");
        assert_eq!(actual, expected, "{text}");
    }
    assert_eq!(
        PauliPattern::parse("_{0}")
            .unwrap()
            .enumerate_matches::<u64>(0)
            .count(),
        1
    );
}

#[test]
#[should_panic(expected = "Star patterns are not supported")]
fn enumeration_rejects_stars() {
    PauliPattern::zero_state().enumerate_matches::<u64>(4);
}

#[test]
#[should_panic(expected = "pattern exceeds word width")]
fn enumeration_rejects_overlong_patterns() {
    PauliPattern::parse("X{5}")
        .unwrap()
        .enumerate_matches::<u64>(4);
}

#[test]
#[should_panic(expected = "pattern positions must not overlap")]
fn enumeration_rejects_overlapping_positions() {
    PauliPattern::parse("X{2}Z0")
        .unwrap()
        .enumerate_matches::<u64>(4);
}

#[test]
fn parsed_readout_matches_fixed_readout_and_excludes_loss() {
    for width in [0, 1, 32, 64] {
        let mut sum = LossyPauliSum::<f64>::new(width);
        let identity = "I".repeat(width);
        sum += (identity.as_str(), 2.0);
        for site in 0..width {
            for letter in ["X", "Y", "Z", "L"] {
                let mut word = identity.clone();
                word.replace_range(site..site + 1, letter);
                sum += (word.as_str(), 1.0);
            }
        }
        for p in [
            PauliPattern::zero_state(),
            PauliPattern::parse(format!("Z?{{{width}}}")).unwrap(),
        ] {
            assert_eq!(sum.trace(&p), sum.trace(&Pattern::zero_state(width)));
            let expected: f64 = sum
                .iter()
                .filter(|(w, _)| p.matches(w))
                .map(|(_, c)| c)
                .sum();
            assert_eq!(sum.trace(&p), expected);
        }
    }
    let lost = LossyPauliWord::<u64>::from("L");
    assert!(PauliPattern::parse("_*").unwrap().matches(&lost));
    assert!(PauliPattern::parse("[XYZ]?{1}").unwrap().matches(&lost));
    assert!(!PauliPattern::parse("Z?*").unwrap().matches(&lost));
    let mut sum = PauliSum::<f64>::new(2);
    sum += ("XZ", 3.0);
    sum += ("XI", 4.0);
    assert_eq!(sum.trace(&PauliPattern::parse("X0Z1").unwrap()), 3.0);
}

#[test]
fn constructors_preserve_live_only_sets_and_wildcards() {
    let live = SiteSet::I | SiteSet::X | SiteSet::Y | SiteSet::Z;
    let mut sum = LossyPauliSum::<f64>::new(1);
    for (word, coeff) in [("I", 1.0), ("X", 2.0), ("Y", 4.0), ("Z", 8.0), ("L", 16.0)] {
        sum += (word, coeff);
    }
    for set in [live, SiteSet::ANY] {
        let expected = sum.trace(&Pattern::from(vec![set]));
        for pattern in [
            PauliPattern::new([set], SiteSet::I),
            PauliPattern::repeated(set),
        ] {
            assert_eq!(sum.trace(&pattern), expected);
            let restored = PauliPattern::parse(pattern.to_string()).unwrap();
            assert_eq!(sum.trace(&restored), expected);
            for word in ["I", "X", "Y", "Z", "L"] {
                let word = LossyPauliWord::<u64>::from(word);
                assert_eq!(pattern.matches(&word), restored.matches(&word));
                assert_eq!(
                    pattern.matches(&word),
                    word.to_string() != "L" || set == SiteSet::ANY
                );
            }
        }
    }
    for text in ["_*", "[XYZ]?*"] {
        assert_eq!(sum.trace(&PauliPattern::parse(text).unwrap()), 31.0);
    }
}

#[test]
fn live_only_atoms_reject_loss_in_repeats_and_greedy_tails() {
    for text in ["[IXYZ]{3}", "[IXYZ]*", "[IXYZ]?{3}"] {
        let pattern = PauliPattern::parse(text).unwrap();
        assert_eq!(PauliPattern::parse(pattern.to_string()).unwrap(), pattern);
        assert!(pattern.matches(&LossyPauliWord::<u64>::from("IXZ")));
        for word in ["LII", "ILI", "IIL"] {
            assert!(
                !pattern.matches(&LossyPauliWord::<u64>::from(word)),
                "{text}: {word}"
            );
        }
    }
}
