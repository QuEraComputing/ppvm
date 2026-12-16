// SPDX-FileCopyrightText: 2026 The PPVM Authors
// SPDX-License-Identifier: Apache-2.0

//! Golden files from ppvm 4cbc35658 with vihaco 0.8.0, generated in this crate
//! with `ppvm dump tests/<name>.sst -o tests/v3/<name>.ssb`. Keep the original
//! bytes even as the source fixtures and current writer evolve.

use ppvm_vihaco::{bytecode::module_from_bytes, compile_program, shots::run_shots};

#[test]
fn v3_programs_match_source() -> eyre::Result<()> {
    for (name, bytes, source) in [
        (
            "branch",
            include_bytes!("v3/branch_on_outcome_x.ssb").as_slice(),
            include_str!("branch_on_outcome_x.sst"),
        ),
        (
            "call and loss",
            include_bytes!("v3/function_call_branch_both.ssb").as_slice(),
            include_str!("function_call_branch_both.sst"),
        ),
        (
            "trace",
            include_bytes!("v3/paulisum_bell_trace.ssb").as_slice(),
            include_str!("paulisum_bell_trace.sst"),
        ),
    ] {
        assert_eq!(bytes[4..6], 3u16.to_le_bytes());
        let legacy = module_from_bytes(bytes)?;
        let current = compile_program(source)?;
        assert_eq!(legacy.extra, current.extra, "{name}");
        assert_eq!(
            run_shots(&legacy, 64, Some(7))?,
            run_shots(&current, 64, Some(7))?,
            "{name}"
        );
    }
    Ok(())
}
