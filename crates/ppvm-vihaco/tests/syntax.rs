// SPDX-FileCopyrightText: 2026 The PPVM Authors
// SPDX-License-Identifier: Apache-2.0

//! Circuit tokens parse through the composite's syntax, as they appear in `.sst`.
//!
//! Several tokens share a prefix, so the dialect's declaration order is
//! load-bearing: the longer token must win.

use chumsky::Parser as _;
use ppvm_vihaco::composite::PPVM;
use vihaco::{HasInstructionSet, Parse, instruction_pat};

type Syntax = <PPVM as HasInstructionSet>::Syntax;

/// Parse `circuit::circuit::<token>`.
fn parse(token: &str) -> Option<Syntax> {
    let src = format!("circuit::circuit::{token}");
    Syntax::parser().parse(src.as_str()).into_result().ok()
}

macro_rules! assert_parses_to {
    ($token:literal, $leaf:ident) => {
        assert!(
            matches!(parse($token), Some(instruction_pat!(circuit::circuit::$leaf(_) in Syntax))),
            "token `{}` should parse as {}",
            $token, stringify!($leaf)
        )
    };
}

#[test]
fn parses_t_family_without_prefix_collision() {
    // `t` is a prefix of `t_adj`, `trace`, `truncate`, and `twoqubitpaulierror`.
    assert_parses_to!("t", T);
    assert_parses_to!("t_adj", TAdj);
    assert_parses_to!("trace", Trace);
    assert_parses_to!("truncate", Truncate);
    assert_parses_to!("twoqubitpaulierror", TwoQubitPauliError);
}

#[test]
fn parses_s_family_without_prefix_collision() {
    // `s` is a prefix of `s_adj`, `sqrt_x`, `sqrt_y`, etc.
    assert_parses_to!("s", S);
    assert_parses_to!("s_adj", SAdj);
    assert_parses_to!("sqrt_x", SqrtX);
    assert_parses_to!("sqrt_x_adj", SqrtXAdj);
    assert_parses_to!("sqrt_y", SqrtY);
    assert_parses_to!("sqrt_y_adj", SqrtYAdj);
}

#[test]
fn rejects_unknown_token() {
    assert_eq!(parse("nope"), None);
    for token in ["tadj", "sadj", "sqrtx", "sqrtxadj", "sqrty", "sqrtyadj"] {
        assert_eq!(parse(token), None, "legacy compact token `{token}`");
    }
}

#[test]
fn rejects_pascal_case_token() {
    // Tokens are lowercase; the Rust type name must not parse.
    assert_eq!(parse("CNOT"), None);
}

#[test]
fn parses_batched_tokens_without_prefix_collision() {
    // Each base token is a prefix of its batched form, e.g. `x` of `x_many`.
    assert_parses_to!("x_many", XMany);
    assert_parses_to!("y_many", YMany);
    assert_parses_to!("z_many", ZMany);
    assert_parses_to!("h_many", HMany);
    assert_parses_to!("s_many", SMany);
    assert_parses_to!("s_adj_many", SAdjMany);
    assert_parses_to!("t_many", TMany);
    assert_parses_to!("t_adj_many", TAdjMany);
    assert_parses_to!("sqrt_x_many", SqrtXMany);
    assert_parses_to!("sqrt_x_adj_many", SqrtXAdjMany);
    assert_parses_to!("sqrt_y_many", SqrtYMany);
    assert_parses_to!("sqrt_y_adj_many", SqrtYAdjMany);
    assert_parses_to!("reset_many", ResetMany);
    assert_parses_to!("measure_many", MeasureMany);
    assert_parses_to!("cnot_many", CNOTMany);
    assert_parses_to!("cz_many", CZMany);
    assert_parses_to!("rx_many", RXMany);
    assert_parses_to!("ry_many", RYMany);
    assert_parses_to!("rz_many", RZMany);
    assert_parses_to!("depolarize_many", DepolarizeMany);
    assert_parses_to!("loss_many", LossMany);
    assert_parses_to!("rxx_many", RXXMany);
    assert_parses_to!("ryy_many", RYYMany);
    assert_parses_to!("rzz_many", RZZMany);
    assert_parses_to!("depolarize2_many", Depolarize2Many);
    assert_parses_to!("u3_many", U3Many);
    assert_parses_to!("paulierror_many", PauliErrorMany);
    assert_parses_to!("correlatedloss_many", CorrelatedLossMany);
    assert_parses_to!("twoqubitpaulierror_many", TwoQubitPauliErrorMany);
}
