// SPDX-FileCopyrightText: 2026 The PPVM Authors
// SPDX-License-Identifier: Apache-2.0

//! Turning PPVM program source into a [`PPVMModule`] ready to execute.

use crate::composite::{PPVM, PPVMModule};
use crate::header::{HeaderDeclaration, collect_header};
use vihaco::loader::MetadataLoweringContext;
use vihaco::syntax::{HeaderDeclarations, ParsedModule};
use vihaco::{HasInstructionSet, NoContext, SSTFile};

/// Name of the SST section holding the PPVM program.
pub const PPVM_SECTION: &str = "ppvm";

type SourceInstruction = <PPVM as HasInstructionSet>::Syntax;

/// A parsed PPVM program with its header directives, instructions and symbols.
pub type ParsedProgram = ParsedModule<SourceInstruction, HeaderDeclarations<HeaderDeclaration>>;

/// Parse SST source into its header directives, instructions and symbols.
pub fn parse_program(source: &str) -> eyre::Result<ParsedProgram> {
    if source.trim_start().lines().next().map(str::trim) == Some("sst v1") {
        eyre::bail!(
            "SST v1 is no longer supported. Convert to SST v2 using the migration example in https://github.com/QuEraComputing/ppvm/tree/main/crates/ppvm-vihaco#sst-migration"
        );
    }
    let file = SSTFile::<NoContext>::from_text(source)?;
    let section = file
        .section(PPVM_SECTION)
        .ok_or_else(|| eyre::eyre!("missing `{PPVM_SECTION}` section"))?;

    ParsedProgram::parse_section(section)
}

/// Parse and lower SST source into a module whose `extra` is the device info.
pub fn compile_program(source: &str) -> eyre::Result<PPVMModule> {
    let mut parsed = parse_program(source)?;
    let metadata = collect_header(std::mem::take(&mut parsed.header.0))?;
    eyre::ensure!(
        metadata.main_function.is_some(),
        "missing `.entry` directive"
    );
    let mut context = MetadataLoweringContext::new(&metadata, &parsed.symbols)?;
    parsed.lower_with_metadata(metadata, &mut context)
}

/// Read a file into a module, auto-detecting the format: a leading PPVM magic
/// is read as `.ssb` bytecode, anything else is compiled as `.sst` source.
pub fn load_module_file(path: &str) -> eyre::Result<PPVMModule> {
    let bytes = std::fs::read(path)?;
    if crate::bytecode::is_bytecode(&bytes) {
        crate::bytecode::module_from_bytes(&bytes)
    } else {
        compile_program(std::str::from_utf8(&bytes)?)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::measurements::MeasurementOutcome;

    /// X on |0> then measure: the outcome is deterministically 1.
    const FLIP_AND_MEASURE: &str = r#"sst v2
.section ppvm
.header
    circuit.n_qubits 1
    .file "flip.sst"
    .func @main(), locals 0
    .entry @main
.text
@main:
    execution::program::const_u64 0
    circuit::circuit::x
    execution::program::const_u64 0
    circuit::circuit::measure
    execution::program::ret 0
"#;

    #[test]
    fn compiled_program_runs_on_the_declared_device() -> eyre::Result<()> {
        let module = compile_program(FLIP_AND_MEASURE)?;
        assert_eq!(module.extra.n_qubits, 1);

        let mut machine = PPVM::new(&module.extra, Some(0))?;
        vihaco::execute(&module, &mut machine, &[])?;
        assert_eq!(machine.measurement_record().len(), 1);
        assert_eq!(
            machine.measurement_record()[0].as_slice(),
            [MeasurementOutcome::One]
        );
        Ok(())
    }

    #[test]
    fn rejects_legacy_syntax_and_invalid_programs() {
        let legacy = parse_program("sst v1\n.section(root):").unwrap_err();
        assert!(legacy.to_string().contains("SST v2"));
        for invalid in [
            FLIP_AND_MEASURE.replace(".section ppvm", ".section other"),
            FLIP_AND_MEASURE.replace("@main:", "@main:\n@main:"),
            FLIP_AND_MEASURE.replace(".entry @main", ""),
            FLIP_AND_MEASURE.replace(".entry @main", ".entry @main\n.entry @main"),
            FLIP_AND_MEASURE.replace("ret 0", "br @missing"),
            FLIP_AND_MEASURE.replace("ret 0", "call 0, @missing"),
        ] {
            assert!(compile_program(&invalid).is_err(), "{invalid}");
        }
    }

    #[test]
    fn repeated_directives_and_trace_literals_survive_lowering() -> eyre::Result<()> {
        let source = FLIP_AND_MEASURE
            .replace(
                "circuit.n_qubits 1",
                "circuit.n_qubits 3\ncircuit.n_qubits 1",
            )
            .replace(
                "execution::program::ret 0",
                &"execution::program::const_string \"Z0\"\ncircuit::circuit::trace\n".repeat(2),
            );
        let module = compile_program(&format!("{source}execution::program::ret 0\n"))?;
        assert_eq!(module.extra.n_qubits, 1);
        assert_eq!(module.strings.iter().filter(|s| *s == "Z0").count(), 1);
        let mut machine = PPVM::new(&module.extra, Some(0))?;
        machine.run(&module)?;
        assert_eq!(machine.trace_record(), [-1.0, -1.0]);
        Ok(())
    }
}
