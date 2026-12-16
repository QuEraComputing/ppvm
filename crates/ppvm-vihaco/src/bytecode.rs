// SPDX-FileCopyrightText: 2026 The PPVM Authors
// SPDX-License-Identifier: Apache-2.0

//! Binary bytecode (`.ssb`) round-trip for PPVM modules.
//!
//! Serializes a compiled [`PPVMModule`] to a little-endian container — header
//! (magic + version + device info) → strings → functions → structs → symbols → entry → code —
//! and reads it back. Each instruction is a `u16` opcode followed by its
//! payload fields, as listed in the composite opcode table.

use std::io::{Read, Write};
use vihaco::instruction::{FromBytes, WriteBytes};
use vihaco::instruction_pat;
use vihaco::module::{FieldInfo, FunctionDecl, Parameter, Signature, StructInfo, Symbol};
use vihaco::{HasInstructionSet, Type};
use vihaco_cpu::cpu;

use crate::PPVMModule;
use crate::composite::opcodes::{self, write_instruction};
use crate::composite::{BackendKind, PPVM, PPVM_MAGIC, PPVMDeviceInfo};

type Instruction = <PPVM as HasInstructionSet>::Runtime;

fn read_instruction<R: Read>(r: &mut R, version: u16) -> eyre::Result<Instruction> {
    let opcode = read_u16(r)?;
    if version == INDEXED_LABEL_VERSION {
        eyre::ensure!(
            !(30..=36).contains(&opcode),
            "unsupported v3 heap opcode {opcode}. Convert the source to typed heap operations and recompile"
        );
        eyre::ensure!(opcode <= 201, "unknown v3 opcode {opcode}");
    }
    opcodes::decode(opcode, r)
}

/// Current `.ssb` format version. v5 adds struct declarations and typed heap
/// instructions. v4 was an unpublished flat-SST prototype.
pub const PPVM_BYTECODE_VERSION: u16 = 5;
const INDEXED_LABEL_VERSION: u16 = 3;

/// Byte length of the fixed portion of the header. The actual `header_size`
/// in the stream may exceed this when the optional `observable` string is
/// populated; the reader uses `header_size` to skip to the strings section.
///
/// Field widths (bytes): magic(4) + version(2) + header_size(4) + n_qubits(4)
/// + coefficient_threshold(8) + backend(1) + max_pauli_weight_present(1)
/// + max_pauli_weight(8) + observable_present(1) = 33.
const FIXED_HEADER_SIZE: u32 = 4 + 2 + 4 + 4 + 8 + 1 + 1 + 8 + 1;

/// Serialize a compiled module to the `.ssb` byte stream.
pub fn write_module<W: Write>(module: &PPVMModule, w: &mut W) -> eyre::Result<()> {
    if !module.constants.is_empty() || !module.source_symbols.is_empty() {
        return Err(eyre::eyre!(
            "bytecode cannot represent constants or source symbols"
        ));
    }

    let info = &module.extra;
    let n_qubits = u32::try_from(info.n_qubits)
        .map_err(|_| eyre::eyre!("n_qubits {} does not fit in u32", info.n_qubits))?;

    // The header is `FIXED_HEADER_SIZE` bytes plus, when an observable is
    // present, a u32 length followed by its UTF-8 bytes.
    let observable_bytes: &[u8] = info
        .observable
        .as_ref()
        .map(String::as_bytes)
        .unwrap_or(&[]);
    let observable_present: u8 = u8::from(info.observable.is_some());
    let observable_len = u32::try_from(observable_bytes.len()).map_err(|_| {
        eyre::eyre!(
            "observable length {} does not fit in u32",
            observable_bytes.len()
        )
    })?;
    let header_size = if info.observable.is_some() {
        (FIXED_HEADER_SIZE + 4)
            .checked_add(observable_len)
            .ok_or_else(|| eyre::eyre!("device header exceeds u32"))?
    } else {
        FIXED_HEADER_SIZE
    };

    // Header.
    w.write_all(&PPVM_MAGIC.to_le_bytes())?;
    w.write_all(&PPVM_BYTECODE_VERSION.to_le_bytes())?;
    w.write_all(&header_size.to_le_bytes())?;
    w.write_all(&n_qubits.to_le_bytes())?;
    w.write_all(&info.coefficient_threshold.to_le_bytes())?;
    w.write_all(&[backend_to_u8(info.backend)])?;
    let (mpw_present, mpw_value) = match info.max_pauli_weight {
        Some(w) => (
            1u8,
            u64::try_from(w)
                .map_err(|_| eyre::eyre!("max_pauli_weight {} does not fit in u64", w))?,
        ),
        None => (0u8, 0u64),
    };
    w.write_all(&[mpw_present])?;
    w.write_all(&mpw_value.to_le_bytes())?;
    w.write_all(&[observable_present])?;
    if info.observable.is_some() {
        w.write_all(&observable_len.to_le_bytes())?;
        w.write_all(observable_bytes)?;
    }

    // Strings section: count, then each entry as len-prefixed UTF-8.
    let string_count =
        u32::try_from(module.strings.len()).map_err(|_| eyre::eyre!("string count exceeds u32"))?;
    w.write_all(&string_count.to_le_bytes())?;
    for s in &module.strings {
        let len = u32::try_from(s.len()).map_err(|_| eyre::eyre!("string length exceeds u32"))?;
        w.write_all(&len.to_le_bytes())?;
        w.write_all(s.as_bytes())?;
    }

    // v5 derives function ranges from the symbols, just like SST.
    write_u32(w, u32::try_from(module.functions.len())?)?;
    for function in &module.functions {
        write_u32(w, function.name)?;
        write_u32(w, function.local_count)?;
        write_u32(w, function.file)?;
        write_u32(w, u32::try_from(function.signature.params.len())?)?;
        for parameter in &function.signature.params {
            write_u32(w, parameter.name)?;
            parameter.ty.write_bytes(w)?;
        }
        write_u32(w, u32::try_from(function.signature.ret.len())?)?;
        for ty in &function.signature.ret {
            ty.write_bytes(w)?;
        }
    }
    write_u32(w, u32::try_from(module.structs.len())?)?;
    for info in &module.structs {
        write_u32(w, info.name)?;
        write_u32(w, u32::try_from(info.fields.len())?)?;
        for field in &info.fields {
            write_u32(w, field.name)?;
            field.ty.write_bytes(w)?;
        }
    }
    write_u32(w, u32::try_from(module.symbols.len())?)?;
    for symbol in &module.symbols {
        write_u32(w, symbol.address)?;
        write_u32(w, u32::try_from(symbol.name.len())?)?;
        w.write_all(symbol.name.as_bytes())?;
    }
    write_u32(w, module.main_function.unwrap_or(u32::MAX))?;

    // Code section: count, then the opcode and payload of each instruction.
    let code_count =
        u32::try_from(module.code.len()).map_err(|_| eyre::eyre!("code length exceeds u32"))?;
    w.write_all(&code_count.to_le_bytes())?;
    for inst in &module.code {
        write_instruction(inst, w)?;
    }

    Ok(())
}

/// Reconstruct a module from a `.ssb` byte stream.
pub fn read_module<R: Read>(r: &mut R) -> eyre::Result<PPVMModule> {
    // Header.
    let magic = read_u32(r)?;
    if magic != PPVM_MAGIC {
        return Err(eyre::eyre!(
            "not a PPVM bytecode file (magic 0x{magic:08X})"
        ));
    }
    let version = read_u16(r)?;
    if !matches!(version, INDEXED_LABEL_VERSION | PPVM_BYTECODE_VERSION) {
        return Err(eyre::eyre!("unsupported bytecode version {version}"));
    }
    let header_size = read_u32(r)?;
    let n_qubits = read_u32(r)? as usize;
    let coefficient_threshold = read_f64(r)?;
    let backend = backend_from_u8(read_u8(r)?)?;
    let mpw_present = read_u8(r)?;
    let mpw_value = read_u64(r)?;
    let max_pauli_weight = match mpw_present {
        0 => None,
        1 => Some(usize::try_from(mpw_value).map_err(|_| {
            eyre::eyre!("max_pauli_weight {mpw_value} does not fit in usize on this platform")
        })?),
        other => {
            return Err(eyre::eyre!(
                "invalid max_pauli_weight presence byte {other}"
            ));
        }
    };
    let observable_present = read_u8(r)?;
    let observable = match observable_present {
        0 => None,
        1 => Some(read_string(r)?),
        other => {
            return Err(eyre::eyre!("invalid observable presence byte {other}"));
        }
    };

    // Sections begin at `header_size`; skip any header bytes beyond what this
    // reader knows about (forward compat / self-description).
    let consumed =
        u64::from(FIXED_HEADER_SIZE) + observable.as_ref().map_or(0, |s| 4 + s.len() as u64);
    let padding = u64::from(header_size)
        .checked_sub(consumed)
        .ok_or_else(|| {
            eyre::eyre!(
                "header_size {header_size} smaller than the {consumed} bytes already consumed"
            )
        })?;
    skip_bytes(r, padding)?;

    // Don't pre-allocate from an untrusted count; grow as entries are read.
    let string_count = read_u32(r)?;
    let mut strings = Vec::new();
    for _ in 0..string_count {
        strings.push(read_string(r)?);
    }

    let function_count = read_u32(r)?;
    let mut functions = Vec::new();
    let mut symbols = Vec::new();
    let mut legacy_ends = Vec::new();
    for _ in 0..function_count {
        let name = read_u32(r)?;
        let local_count = read_u32(r)?;
        if version == INDEXED_LABEL_VERSION {
            // In v3 only branch labels had their own table.
            let address = read_u32(r)?;
            legacy_ends.push(read_u32(r)?);
            let name = strings
                .get(name as usize)
                .ok_or_else(|| eyre::eyre!("function name index {name} is out of bounds"))?;
            symbols.push(Symbol {
                name: name.clone(),
                address,
            });
        }
        let file = read_u32(r)?;
        let parameter_count = read_u32(r)?;
        let mut params = Vec::new();
        for _ in 0..parameter_count {
            params.push(Parameter {
                name: read_u32(r)?,
                ty: Type::from_bytes(r)?,
            });
        }
        let return_count = read_u32(r)?;
        let mut ret = Vec::new();
        for _ in 0..return_count {
            ret.push(Type::from_bytes(r)?);
        }
        functions.push(FunctionDecl {
            name,
            signature: Signature { params, ret },
            local_count,
            file,
        });
    }
    let mut structs = Vec::new();
    if version == PPVM_BYTECODE_VERSION {
        for _ in 0..read_u32(r)? {
            let name = read_u32(r)?;
            let mut fields = Vec::new();
            for _ in 0..read_u32(r)? {
                fields.push(FieldInfo {
                    name: read_u32(r)?,
                    ty: Type::from_bytes(r)?,
                });
            }
            structs.push(StructInfo { name, fields });
        }
    }
    let symbol_count = read_u32(r)?;
    for _ in 0..symbol_count {
        let address = read_u32(r)?;
        let name = if version == INDEXED_LABEL_VERSION {
            let index = read_u32(r)? as usize;
            strings
                .get(index)
                .ok_or_else(|| eyre::eyre!("label name index {index} is out of bounds"))?
                .clone()
        } else {
            read_string(r)?
        };
        symbols.push(Symbol { name, address });
    }
    let main = read_u32(r)?;
    let main_function = (main != u32::MAX).then_some(main);

    let code_count = read_u32(r)?;
    let mut code = Vec::new();
    for _ in 0..code_count {
        code.push(read_instruction(r, version)?);
    }

    let metadata = crate::header::Metadata {
        extra: PPVMDeviceInfo {
            magic,
            n_qubits,
            coefficient_threshold,
            backend,
            observable,
            max_pauli_weight,
        },
        strings,
        functions,
        structs,
        main_function,
        constants: Vec::new(),
        source_symbols: Vec::new(),
    };
    let module = metadata.into_module(code, symbols)?;
    for (function, end) in module.functions.iter().zip(legacy_ends) {
        eyre::ensure!(
            function.end_address == end,
            "inconsistent v3 function range"
        );
    }
    validate_heap_operands(&module)?;
    Ok(module)
}

// Binary inputs bypass SST lowering. Check the embedded CPU layouts against
// the declarations before the machine can use them to consume stack values.
fn validate_heap_operands(module: &PPVMModule) -> eyre::Result<()> {
    let field_count = |id: u32| {
        module
            .structs
            .get(id as usize)
            .map(|s| s.fields.len())
            .ok_or_else(|| eyre::eyre!("unknown struct index {id}"))
    };
    for inst in &module.code {
        match inst {
            instruction_pat!(cpu::cpu::StructNew(cpu::StructNew(layout)) in Instruction) => {
                eyre::ensure!(
                    layout.field_count as usize == field_count(layout.struct_id)?,
                    "incorrect struct field count"
                );
            }
            instruction_pat!(cpu::cpu::GetField(cpu::GetField(field)) in Instruction)
            | instruction_pat!(cpu::cpu::SetField(cpu::SetField(field)) in Instruction) => {
                eyre::ensure!(
                    (field.slot as usize) < field_count(field.struct_id)?,
                    "invalid struct field slot"
                );
            }
            instruction_pat!(cpu::cpu::ArrayNew(cpu::ArrayNew(ty, _)) in Instruction)
            | instruction_pat!(cpu::cpu::ArrayGet(cpu::ArrayGet(ty)) in Instruction)
            | instruction_pat!(cpu::cpu::ArraySet(cpu::ArraySet(ty)) in Instruction)
            | instruction_pat!(cpu::cpu::ArrayReserve(cpu::ArrayReserve(ty)) in Instruction)
            | instruction_pat!(cpu::cpu::ArrayPush(cpu::ArrayPush(ty)) in Instruction) => {
                let mut valid = Ok(());
                ty.visit_struct_refs(&mut |id| valid = field_count(id).map(|_| ()));
                valid?;
            }
            _ => {}
        }
    }
    Ok(())
}

fn backend_to_u8(backend: BackendKind) -> u8 {
    match backend {
        BackendKind::Tableau => 0,
        BackendKind::PauliSum => 1,
        BackendKind::LossyPauliSum => 2,
    }
}

fn backend_from_u8(byte: u8) -> eyre::Result<BackendKind> {
    match byte {
        0 => Ok(BackendKind::Tableau),
        1 => Ok(BackendKind::PauliSum),
        2 => Ok(BackendKind::LossyPauliSum),
        other => Err(eyre::eyre!("invalid backend tag {other}")),
    }
}

/// Serialize a module to an owned byte vector.
pub fn module_to_bytes(module: &PPVMModule) -> eyre::Result<Vec<u8>> {
    let mut buf = Vec::new();
    write_module(module, &mut buf)?;
    Ok(buf)
}

/// Reconstruct a module from a byte slice.
pub fn module_from_bytes(bytes: &[u8]) -> eyre::Result<PPVMModule> {
    read_module(&mut &bytes[..])
}

/// Cheap sniff: does this byte stream begin with the PPVM `.ssb` magic?
///
/// Reads the leading four bytes the same way [`read_module`] does — as a
/// little-endian `u32` — so a positive result here means [`read_module`] will
/// accept the magic. A stream shorter than the magic is not bytecode.
pub fn is_bytecode(bytes: &[u8]) -> bool {
    bytes.len() >= 4 && u32::from_le_bytes([bytes[0], bytes[1], bytes[2], bytes[3]]) == PPVM_MAGIC
}

/// "Dump": compile `.sst` source straight to the `.ssb` byte stream.
pub fn compile_to_bytes(source: &str) -> eyre::Result<Vec<u8>> {
    let module = crate::compile_program(source)?;
    module_to_bytes(&module)
}

fn read_string(r: &mut impl Read) -> eyre::Result<String> {
    // Only allocate as bytes arrive, even if the length prefix is corrupt.
    let len = u64::from(read_u32(r)?);
    let mut bytes = Vec::new();
    let read = r.take(len).read_to_end(&mut bytes)?;
    eyre::ensure!(read as u64 == len, "truncated bytecode string");
    Ok(String::from_utf8(bytes)?)
}

fn read_u8<R: Read>(r: &mut R) -> eyre::Result<u8> {
    let mut b = [0u8; 1];
    r.read_exact(&mut b)?;
    Ok(b[0])
}

fn write_u32<W: Write>(w: &mut W, value: u32) -> eyre::Result<()> {
    w.write_all(&value.to_le_bytes())?;
    Ok(())
}

fn read_u16<R: Read>(r: &mut R) -> eyre::Result<u16> {
    let mut b = [0u8; 2];
    r.read_exact(&mut b)?;
    Ok(u16::from_le_bytes(b))
}

fn read_u32<R: Read>(r: &mut R) -> eyre::Result<u32> {
    let mut b = [0u8; 4];
    r.read_exact(&mut b)?;
    Ok(u32::from_le_bytes(b))
}

fn read_u64<R: Read>(r: &mut R) -> eyre::Result<u64> {
    let mut b = [0u8; 8];
    r.read_exact(&mut b)?;
    Ok(u64::from_le_bytes(b))
}

fn read_f64<R: Read>(r: &mut R) -> eyre::Result<f64> {
    let mut b = [0u8; 8];
    r.read_exact(&mut b)?;
    Ok(f64::from_le_bytes(b))
}

fn skip_bytes<R: Read>(r: &mut R, n: u64) -> eyre::Result<()> {
    let skipped = std::io::copy(&mut r.take(n), &mut std::io::sink())?;
    if skipped != n {
        return Err(eyre::eyre!("unexpected EOF skipping {n} header bytes"));
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::compile_program;
    use crate::composite::opcodes::every_instruction;

    fn round_trip(module: &PPVMModule) -> PPVMModule {
        module_from_bytes(&module_to_bytes(module).unwrap()).unwrap()
    }

    fn fixture_paths() -> Vec<std::path::PathBuf> {
        let dir = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests");
        let mut paths: Vec<_> = std::fs::read_dir(dir)
            .unwrap()
            .map(|entry| entry.unwrap().path())
            .filter(|path| path.extension().is_some_and(|ext| ext == "sst"))
            .collect();
        paths.sort();
        paths
    }

    #[test]
    fn every_instruction_round_trips() {
        for inst in every_instruction() {
            let mut bytes = Vec::new();
            write_instruction(&inst, &mut bytes).unwrap();
            let mut input = bytes.as_slice();
            assert_eq!(
                read_instruction(&mut input, PPVM_BYTECODE_VERSION).unwrap(),
                inst
            );
            assert!(input.is_empty());
        }
    }

    #[test]
    fn v3_rejects_legacy_heap_and_new_opcodes() {
        for opcode in 30u16..=36 {
            let err = read_instruction(&mut opcode.to_le_bytes().as_slice(), INDEXED_LABEL_VERSION)
                .unwrap_err();
            assert!(err.to_string().contains("v3 heap opcode"), "{err}");
        }
        for opcode in 202u16..=210 {
            assert!(
                read_instruction(&mut opcode.to_le_bytes().as_slice(), INDEXED_LABEL_VERSION)
                    .is_err()
            );
        }
    }

    #[test]
    fn rejects_corrupt_symbols_and_types() -> eyre::Result<()> {
        let mut module = compile_program(include_str!("../tests/measure_zero.sst"))?;
        module.symbols[0].address = u32::MAX;
        assert!(module_from_bytes(&module_to_bytes(&module)?).is_err());
        let mut truncated = u32::MAX.to_le_bytes().to_vec();
        truncated.extend_from_slice(b"short");
        assert!(read_string(&mut truncated.as_slice()).is_err());
        let invalid_utf8 = [1, 0, 0, 0, 0xff];
        assert!(read_string(&mut invalid_utf8.as_slice()).is_err());
        let mut nested = 203u16.to_le_bytes().to_vec(); // ArrayGet
        nested.extend([0x0c; Type::MAX_ARRAY_DEPTH + 1]);
        Type::U64.write_bytes(&mut nested)?;
        assert!(read_instruction(&mut nested.as_slice(), PPVM_BYTECODE_VERSION).is_err());
        Ok(())
    }

    #[test]
    fn every_fixture_round_trips() {
        let paths = fixture_paths();
        assert!(!paths.is_empty());
        for path in paths {
            let module = compile_program(&std::fs::read_to_string(&path).unwrap())
                .unwrap_or_else(|e| panic!("compile {}: {e:?}", path.display()));
            assert_eq!(round_trip(&module), module, "{}", path.display());
        }
    }

    #[test]
    fn round_trips_device_info() {
        let mut m = PPVMModule::default();
        m.extra.n_qubits = 6;
        m.extra.coefficient_threshold = 1e-9;
        m.extra.backend = BackendKind::PauliSum;
        m.extra.observable = Some("ZZIIII".to_owned());
        m.extra.max_pauli_weight = Some(8);
        assert_eq!(round_trip(&m), m);

        // Absent optional fields take the other encoding path.
        m.extra.backend = BackendKind::LossyPauliSum;
        m.extra.observable = None;
        m.extra.max_pauli_weight = None;
        assert_eq!(round_trip(&m), m);
    }

    #[test]
    fn round_trips_strings() {
        let m = PPVMModule {
            strings: vec![
                String::new(),
                "hello".to_owned(),
                "tab\tnl\nquote\"".to_owned(),
                "üñîçødé ⚛".to_owned(),
            ],
            ..Default::default()
        };
        assert_eq!(round_trip(&m), m);
    }

    #[test]
    fn bytecode_runs_like_source() {
        // Same program and seed, from source and from bytecode: identical records.
        let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/bell.sst");
        let module = compile_program(&std::fs::read_to_string(path).unwrap()).unwrap();
        let loaded = round_trip(&module);
        let records = |m: &PPVMModule| {
            crate::shots::run_shots(m, 64, Some(3))
                .unwrap()
                .into_iter()
                .map(|shot| shot.measurements)
                .collect::<Vec<_>>()
        };
        assert_eq!(records(&loaded), records(&module));
    }

    #[test]
    fn read_honors_header_size_with_padding() {
        let mut m = PPVMModule::default();
        m.extra.n_qubits = 3;
        m.strings = vec!["hi".to_owned()];
        let mut buf = module_to_bytes(&m).unwrap();
        // Grow the header by 4 padding bytes; the reader must skip past them.
        buf[6..10].copy_from_slice(&(FIXED_HEADER_SIZE + 4).to_le_bytes());
        for i in 0..4 {
            buf.insert(FIXED_HEADER_SIZE as usize + i, 0);
        }
        assert_eq!(module_from_bytes(&buf).unwrap(), m);
    }

    #[test]
    fn read_rejects_bad_magic() {
        let mut buf = module_to_bytes(&PPVMModule::default()).unwrap();
        buf[0] ^= 0xFF;
        assert!(!is_bytecode(&buf));
        let err = module_from_bytes(&buf).unwrap_err();
        assert!(
            err.to_string().contains("not a PPVM bytecode file"),
            "{err}"
        );
    }

    #[test]
    fn read_rejects_unsupported_version() {
        let mut buf = module_to_bytes(&PPVMModule::default()).unwrap();
        buf[4..6].copy_from_slice(&(PPVM_BYTECODE_VERSION + 1).to_le_bytes());
        let err = module_from_bytes(&buf).unwrap_err();
        assert!(
            err.to_string().contains("unsupported bytecode version"),
            "{err}"
        );
    }

    #[test]
    fn read_rejects_unknown_opcode() {
        let m = PPVMModule {
            code: vec![every_instruction().remove(0)],
            ..Default::default()
        };
        let mut buf = module_to_bytes(&m).unwrap();
        // The opcode is the first two bytes of the last instruction (`br` + u32).
        let at = buf.len() - 6;
        buf[at..at + 2].copy_from_slice(&u16::MAX.to_le_bytes());
        let err = module_from_bytes(&buf).unwrap_err();
        assert!(err.to_string().contains("unknown opcode"), "{err}");
    }

    #[test]
    fn read_rejects_truncated_input() {
        let m = PPVMModule {
            code: vec![every_instruction().remove(0)],
            ..Default::default()
        };
        let mut buf = module_to_bytes(&m).unwrap();
        buf.truncate(buf.len() - 3); // cut off mid-instruction
        assert!(module_from_bytes(&buf).is_err());
    }
}
