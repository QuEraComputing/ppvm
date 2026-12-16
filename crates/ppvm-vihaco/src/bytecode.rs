// SPDX-FileCopyrightText: 2026 The PPVM Authors
// SPDX-License-Identifier: Apache-2.0

//! Binary bytecode (`.ssb`) round-trip for PPVM modules.
//!
//! Serializes a compiled [`PPVMModule`] to a little-endian container — header
//! (magic + version + device info) → strings → functions → structs → symbols → entry → code —
//! and reads it back. Each instruction is a `u16` opcode followed by its
//! payload fields, as listed in the opcode table below.

use std::io::{Read, Write};
use vihaco::instruction::{FromBytes, WriteBytes};
use vihaco::module::{FieldInfo, FunctionDecl, Parameter, Signature, StructInfo, Symbol};
use vihaco::{HasInstructionSet, Type};
use vihaco_circuit_isa::circuit;
use vihaco_cpu::{FieldSlot, StructLayout, cpu};
use vihaco_stdlib::debugger::dialect::debug;
use vihaco_stdlib::program::program;

use crate::PPVMModule;
use crate::composite::{BackendKind, PPVM, PPVM_MAGIC, PPVMDeviceInfo};

type Instruction = <PPVM as HasInstructionSet>::Runtime;

// Vihaco provides codecs for Type and numeric words. CPU layouts are
// resolved during lowering, so PPVM also stores their two indices/counts.
trait LayoutBytes: Sized {
    fn write_bytes(&self, w: &mut impl Write) -> eyre::Result<()>;
    fn from_bytes(r: &mut impl Read) -> eyre::Result<Self>;
}

impl LayoutBytes for StructLayout {
    fn write_bytes(&self, w: &mut impl Write) -> eyre::Result<()> {
        write_u32(w, self.struct_id)?;
        write_u32(w, self.field_count)
    }

    fn from_bytes(r: &mut impl Read) -> eyre::Result<Self> {
        Ok(Self {
            struct_id: read_u32(r)?,
            field_count: read_u32(r)?,
        })
    }
}

impl LayoutBytes for FieldSlot {
    fn write_bytes(&self, w: &mut impl Write) -> eyre::Result<()> {
        write_u32(w, self.struct_id)?;
        write_u32(w, self.slot)
    }

    fn from_bytes(r: &mut impl Read) -> eyre::Result<Self> {
        Ok(Self {
            struct_id: read_u32(r)?,
            slot: read_u32(r)?,
        })
    }
}

#[cfg(test)]
macro_rules! sample_operand {
    (Type, $next:expr) => {
        Type::array(Type::U64)
    };
    (StructLayout, $next:expr) => {
        StructLayout {
            struct_id: 2,
            field_count: 3,
        }
    };
    (FieldSlot, $next:expr) => {
        FieldSlot {
            struct_id: 2,
            slot: 1,
        }
    };
    ($ty:ident, $next:expr) => {
        <$ty>::from($next())
    };
}

/// Explicit wire IDs keep existing programs stable when instructions retire.
macro_rules! opcode_table {
    ($( $id:literal => $variant:ident = $($seg:ident)::+ $(( $($field:ident: $ty:ident),* ))? ),* $(,)?) => {
        fn write_instruction<W: Write>(inst: &Instruction, w: &mut W) -> eyre::Result<()> {
            match inst {
                $( Instruction::$variant($($seg)::+ $(( $($field),* ))?) => {
                    w.write_all(&($id as u16).to_le_bytes())?;
                    $( $( $field.write_bytes(w)?; )* )?
                } )*
            }
            Ok(())
        }

        #[deny(unreachable_patterns)]
        fn read_instruction<R: Read>(r: &mut R, version: u16) -> eyre::Result<Instruction> {
            let opcode = read_u16(r)?;
            if version == INDEXED_LABEL_VERSION {
                eyre::ensure!(!(30..=36).contains(&opcode),
                    "unsupported v3 heap opcode {opcode}. Convert the source to typed heap operations and recompile");
                eyre::ensure!(opcode <= 201, "unknown v3 opcode {opcode}");
            }
            match opcode {
                $( $id => Ok(Instruction::$variant($($seg)::+ $(( $( <$ty>::from_bytes(r)? ),* ))?)), )*
                _ => Err(eyre::eyre!("unknown opcode {opcode}")),
            }
        }

        #[cfg(test)]
        fn every_instruction() -> Vec<Instruction> {
            let mut values = 1u16..;
            let mut next = || values.next().unwrap();
            vec![$( Instruction::$variant($($seg)::+ $(( $( sample_operand!($ty, next) ),* ))?), )*]
        }
    };
}

opcode_table! {
    // execution::program
    0 => V_execution__program__Branch = program::Branch(a: u32),
    1 => V_execution__program__ConditionalBranch = program::ConditionalBranch(a: u32, b: u32),
    2 => V_execution__program__Return = program::Return(a: u32),
    3 => V_execution__program__IndirectCall = program::IndirectCall,
    4 => V_execution__program__Call = program::Call(a: u32, b: u32),
    5 => V_execution__program__Halt = program::Halt,
    6 => V_execution__program__LoadI32 = program::LoadI32(a: u32),
    7 => V_execution__program__LoadI64 = program::LoadI64(a: u32),
    8 => V_execution__program__LoadU32 = program::LoadU32(a: u32),
    9 => V_execution__program__LoadU64 = program::LoadU64(a: u32),
    10 => V_execution__program__LoadF32 = program::LoadF32(a: u32),
    11 => V_execution__program__LoadF64 = program::LoadF64(a: u32),
    12 => V_execution__program__LoadBool = program::LoadBool(a: u32),
    13 => V_execution__program__StoreI32 = program::StoreI32(a: u32),
    14 => V_execution__program__StoreI64 = program::StoreI64(a: u32),
    15 => V_execution__program__StoreU32 = program::StoreU32(a: u32),
    16 => V_execution__program__StoreU64 = program::StoreU64(a: u32),
    17 => V_execution__program__StoreF32 = program::StoreF32(a: u32),
    18 => V_execution__program__StoreF64 = program::StoreF64(a: u32),
    19 => V_execution__program__StoreBool = program::StoreBool(a: u32),
    20 => V_execution__program__Dup = program::Dup,
    21 => V_execution__program__ConstI32 = program::ConstI32(a: u64),
    22 => V_execution__program__ConstI64 = program::ConstI64(a: u64),
    23 => V_execution__program__ConstU32 = program::ConstU32(a: u64),
    24 => V_execution__program__ConstU64 = program::ConstU64(a: u64),
    25 => V_execution__program__ConstF32 = program::ConstF32(a: u64),
    26 => V_execution__program__ConstF64 = program::ConstF64(a: u64),
    27 => V_execution__program__ConstBool = program::ConstBool(a: u64),
    28 => V_execution__program__ConstString = program::ConstString(a: u64),
    29 => V_execution__program__ConstFunctionRef = program::ConstFunctionRef(a: u64),
    // cpu::cpu
    33 => V_cpu__cpu__HeapDealloc = cpu::HeapDealloc,
    37 => V_cpu__cpu__AddI32 = cpu::AddI32,
    38 => V_cpu__cpu__AddF32 = cpu::AddF32,
    39 => V_cpu__cpu__AddI64 = cpu::AddI64,
    40 => V_cpu__cpu__AddU32 = cpu::AddU32,
    41 => V_cpu__cpu__AddU64 = cpu::AddU64,
    42 => V_cpu__cpu__AddF64 = cpu::AddF64,
    43 => V_cpu__cpu__SubI32 = cpu::SubI32,
    44 => V_cpu__cpu__SubI64 = cpu::SubI64,
    45 => V_cpu__cpu__SubU32 = cpu::SubU32,
    46 => V_cpu__cpu__SubU64 = cpu::SubU64,
    47 => V_cpu__cpu__SubF32 = cpu::SubF32,
    48 => V_cpu__cpu__SubF64 = cpu::SubF64,
    49 => V_cpu__cpu__MulI32 = cpu::MulI32,
    50 => V_cpu__cpu__MulI64 = cpu::MulI64,
    51 => V_cpu__cpu__MulU32 = cpu::MulU32,
    52 => V_cpu__cpu__MulU64 = cpu::MulU64,
    53 => V_cpu__cpu__MulF32 = cpu::MulF32,
    54 => V_cpu__cpu__MulF64 = cpu::MulF64,
    55 => V_cpu__cpu__DivI32 = cpu::DivI32,
    56 => V_cpu__cpu__DivI64 = cpu::DivI64,
    57 => V_cpu__cpu__DivU32 = cpu::DivU32,
    58 => V_cpu__cpu__DivU64 = cpu::DivU64,
    59 => V_cpu__cpu__DivF32 = cpu::DivF32,
    60 => V_cpu__cpu__DivF64 = cpu::DivF64,
    61 => V_cpu__cpu__RemI32 = cpu::RemI32,
    62 => V_cpu__cpu__RemI64 = cpu::RemI64,
    63 => V_cpu__cpu__RemU32 = cpu::RemU32,
    64 => V_cpu__cpu__RemU64 = cpu::RemU64,
    65 => V_cpu__cpu__RemF32 = cpu::RemF32,
    66 => V_cpu__cpu__RemF64 = cpu::RemF64,
    67 => V_cpu__cpu__NegI32 = cpu::NegI32,
    68 => V_cpu__cpu__NegI64 = cpu::NegI64,
    69 => V_cpu__cpu__NegF32 = cpu::NegF32,
    70 => V_cpu__cpu__NegF64 = cpu::NegF64,
    71 => V_cpu__cpu__ShlI32 = cpu::ShlI32,
    72 => V_cpu__cpu__ShlI64 = cpu::ShlI64,
    73 => V_cpu__cpu__ShlU32 = cpu::ShlU32,
    74 => V_cpu__cpu__ShlU64 = cpu::ShlU64,
    75 => V_cpu__cpu__ShrI32 = cpu::ShrI32,
    76 => V_cpu__cpu__ShrI64 = cpu::ShrI64,
    77 => V_cpu__cpu__ShrU32 = cpu::ShrU32,
    78 => V_cpu__cpu__ShrU64 = cpu::ShrU64,
    79 => V_cpu__cpu__RolI32 = cpu::RolI32,
    80 => V_cpu__cpu__RolI64 = cpu::RolI64,
    81 => V_cpu__cpu__RolU32 = cpu::RolU32,
    82 => V_cpu__cpu__RolU64 = cpu::RolU64,
    83 => V_cpu__cpu__RorI32 = cpu::RorI32,
    84 => V_cpu__cpu__RorI64 = cpu::RorI64,
    85 => V_cpu__cpu__RorU32 = cpu::RorU32,
    86 => V_cpu__cpu__RorU64 = cpu::RorU64,
    87 => V_cpu__cpu__BitAndI32 = cpu::BitAndI32,
    88 => V_cpu__cpu__BitAndI64 = cpu::BitAndI64,
    89 => V_cpu__cpu__BitAndU32 = cpu::BitAndU32,
    90 => V_cpu__cpu__BitAndU64 = cpu::BitAndU64,
    91 => V_cpu__cpu__BitOrI32 = cpu::BitOrI32,
    92 => V_cpu__cpu__BitOrI64 = cpu::BitOrI64,
    93 => V_cpu__cpu__BitOrU32 = cpu::BitOrU32,
    94 => V_cpu__cpu__BitOrU64 = cpu::BitOrU64,
    95 => V_cpu__cpu__BitXorI32 = cpu::BitXorI32,
    96 => V_cpu__cpu__BitXorI64 = cpu::BitXorI64,
    97 => V_cpu__cpu__BitXorU32 = cpu::BitXorU32,
    98 => V_cpu__cpu__BitXorU64 = cpu::BitXorU64,
    99 => V_cpu__cpu__Not = cpu::Not,
    100 => V_cpu__cpu__And = cpu::And,
    101 => V_cpu__cpu__Or = cpu::Or,
    102 => V_cpu__cpu__Xor = cpu::Xor,
    103 => V_cpu__cpu__EqI32 = cpu::EqI32,
    104 => V_cpu__cpu__EqI64 = cpu::EqI64,
    105 => V_cpu__cpu__EqU32 = cpu::EqU32,
    106 => V_cpu__cpu__EqU64 = cpu::EqU64,
    107 => V_cpu__cpu__EqF32 = cpu::EqF32,
    108 => V_cpu__cpu__EqF64 = cpu::EqF64,
    109 => V_cpu__cpu__NeI32 = cpu::NeI32,
    110 => V_cpu__cpu__NeI64 = cpu::NeI64,
    111 => V_cpu__cpu__NeU32 = cpu::NeU32,
    112 => V_cpu__cpu__NeU64 = cpu::NeU64,
    113 => V_cpu__cpu__NeF32 = cpu::NeF32,
    114 => V_cpu__cpu__NeF64 = cpu::NeF64,
    115 => V_cpu__cpu__LtI32 = cpu::LtI32,
    116 => V_cpu__cpu__LtI64 = cpu::LtI64,
    117 => V_cpu__cpu__LtU32 = cpu::LtU32,
    118 => V_cpu__cpu__LtU64 = cpu::LtU64,
    119 => V_cpu__cpu__LtF32 = cpu::LtF32,
    120 => V_cpu__cpu__LtF64 = cpu::LtF64,
    121 => V_cpu__cpu__GtI32 = cpu::GtI32,
    122 => V_cpu__cpu__GtI64 = cpu::GtI64,
    123 => V_cpu__cpu__GtU32 = cpu::GtU32,
    124 => V_cpu__cpu__GtU64 = cpu::GtU64,
    125 => V_cpu__cpu__GtF32 = cpu::GtF32,
    126 => V_cpu__cpu__GtF64 = cpu::GtF64,
    127 => V_cpu__cpu__LeI32 = cpu::LeI32,
    128 => V_cpu__cpu__LeI64 = cpu::LeI64,
    129 => V_cpu__cpu__LeU32 = cpu::LeU32,
    130 => V_cpu__cpu__LeU64 = cpu::LeU64,
    131 => V_cpu__cpu__LeF32 = cpu::LeF32,
    132 => V_cpu__cpu__LeF64 = cpu::LeF64,
    133 => V_cpu__cpu__GeI32 = cpu::GeI32,
    134 => V_cpu__cpu__GeI64 = cpu::GeI64,
    135 => V_cpu__cpu__GeU32 = cpu::GeU32,
    136 => V_cpu__cpu__GeU64 = cpu::GeU64,
    137 => V_cpu__cpu__GeF32 = cpu::GeF32,
    138 => V_cpu__cpu__GeF64 = cpu::GeF64,
    // circuit::circuit
    139 => V_circuit__circuit__XMany = circuit::XMany,
    140 => V_circuit__circuit__YMany = circuit::YMany,
    141 => V_circuit__circuit__ZMany = circuit::ZMany,
    142 => V_circuit__circuit__HMany = circuit::HMany,
    143 => V_circuit__circuit__SMany = circuit::SMany,
    144 => V_circuit__circuit__SAdjMany = circuit::SAdjMany,
    145 => V_circuit__circuit__TMany = circuit::TMany,
    146 => V_circuit__circuit__TAdjMany = circuit::TAdjMany,
    147 => V_circuit__circuit__SqrtXMany = circuit::SqrtXMany,
    148 => V_circuit__circuit__SqrtXAdjMany = circuit::SqrtXAdjMany,
    149 => V_circuit__circuit__SqrtYMany = circuit::SqrtYMany,
    150 => V_circuit__circuit__SqrtYAdjMany = circuit::SqrtYAdjMany,
    151 => V_circuit__circuit__ResetMany = circuit::ResetMany,
    152 => V_circuit__circuit__MeasureMany = circuit::MeasureMany,
    153 => V_circuit__circuit__CNOTMany = circuit::CNOTMany,
    154 => V_circuit__circuit__CZMany = circuit::CZMany,
    155 => V_circuit__circuit__RXMany = circuit::RXMany,
    156 => V_circuit__circuit__RYMany = circuit::RYMany,
    157 => V_circuit__circuit__RZMany = circuit::RZMany,
    158 => V_circuit__circuit__DepolarizeMany = circuit::DepolarizeMany,
    159 => V_circuit__circuit__LossMany = circuit::LossMany,
    160 => V_circuit__circuit__RXXMany = circuit::RXXMany,
    161 => V_circuit__circuit__RYYMany = circuit::RYYMany,
    162 => V_circuit__circuit__RZZMany = circuit::RZZMany,
    163 => V_circuit__circuit__Depolarize2Many = circuit::Depolarize2Many,
    164 => V_circuit__circuit__U3Many = circuit::U3Many,
    165 => V_circuit__circuit__PauliErrorMany = circuit::PauliErrorMany,
    166 => V_circuit__circuit__CorrelatedLossMany = circuit::CorrelatedLossMany,
    167 => V_circuit__circuit__TwoQubitPauliErrorMany = circuit::TwoQubitPauliErrorMany,
    168 => V_circuit__circuit__TwoQubitPauliError = circuit::TwoQubitPauliError,
    169 => V_circuit__circuit__Truncate = circuit::Truncate,
    170 => V_circuit__circuit__Trace = circuit::Trace,
    171 => V_circuit__circuit__X = circuit::X,
    172 => V_circuit__circuit__Y = circuit::Y,
    173 => V_circuit__circuit__Z = circuit::Z,
    174 => V_circuit__circuit__H = circuit::H,
    175 => V_circuit__circuit__SqrtXAdj = circuit::SqrtXAdj,
    176 => V_circuit__circuit__SqrtX = circuit::SqrtX,
    177 => V_circuit__circuit__SqrtYAdj = circuit::SqrtYAdj,
    178 => V_circuit__circuit__SqrtY = circuit::SqrtY,
    179 => V_circuit__circuit__SAdj = circuit::SAdj,
    180 => V_circuit__circuit__S = circuit::S,
    181 => V_circuit__circuit__CNOT = circuit::CNOT,
    182 => V_circuit__circuit__CZ = circuit::CZ,
    183 => V_circuit__circuit__TAdj = circuit::TAdj,
    184 => V_circuit__circuit__T = circuit::T,
    185 => V_circuit__circuit__RXX = circuit::RXX,
    186 => V_circuit__circuit__RYY = circuit::RYY,
    187 => V_circuit__circuit__RZZ = circuit::RZZ,
    188 => V_circuit__circuit__RX = circuit::RX,
    189 => V_circuit__circuit__RY = circuit::RY,
    190 => V_circuit__circuit__RZ = circuit::RZ,
    191 => V_circuit__circuit__U3 = circuit::U3,
    192 => V_circuit__circuit__Measure = circuit::Measure,
    193 => V_circuit__circuit__Reset = circuit::Reset,
    194 => V_circuit__circuit__R = circuit::R,
    195 => V_circuit__circuit__Loss = circuit::Loss,
    196 => V_circuit__circuit__CorrelatedLoss = circuit::CorrelatedLoss,
    197 => V_circuit__circuit__PauliError = circuit::PauliError,
    198 => V_circuit__circuit__Depolarize2 = circuit::Depolarize2,
    199 => V_circuit__circuit__Depolarize = circuit::Depolarize,
    200 => V_circuit__circuit__Leakage = circuit::Leakage,
    // debugger::debug
    201 => V_debugger__debug__Breakpoint = debug::Breakpoint,
    // Typed heap (v5). Retired IDs 30–32 and 34–36 stay reserved.
    202 => V_cpu__cpu__ArrayNew = cpu::ArrayNew(ty: Type, count: u32),
    203 => V_cpu__cpu__ArrayGet = cpu::ArrayGet(ty: Type),
    204 => V_cpu__cpu__ArraySet = cpu::ArraySet(ty: Type),
    205 => V_cpu__cpu__ArrayReserve = cpu::ArrayReserve(ty: Type),
    206 => V_cpu__cpu__ArrayPush = cpu::ArrayPush(ty: Type),
    207 => V_cpu__cpu__ArrayLen = cpu::ArrayLen,
    208 => V_cpu__cpu__StructNew = cpu::StructNew(layout: StructLayout),
    209 => V_cpu__cpu__GetField = cpu::GetField(field: FieldSlot),
    210 => V_cpu__cpu__SetField = cpu::SetField(field: FieldSlot),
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
            Instruction::V_cpu__cpu__StructNew(cpu::StructNew(layout)) => {
                eyre::ensure!(
                    layout.field_count as usize == field_count(layout.struct_id)?,
                    "incorrect struct field count"
                );
            }
            Instruction::V_cpu__cpu__GetField(cpu::GetField(field))
            | Instruction::V_cpu__cpu__SetField(cpu::SetField(field)) => {
                eyre::ensure!(
                    (field.slot as usize) < field_count(field.struct_id)?,
                    "invalid struct field slot"
                );
            }
            Instruction::V_cpu__cpu__ArrayNew(cpu::ArrayNew(ty, _))
            | Instruction::V_cpu__cpu__ArrayGet(cpu::ArrayGet(ty))
            | Instruction::V_cpu__cpu__ArraySet(cpu::ArraySet(ty))
            | Instruction::V_cpu__cpu__ArrayReserve(cpu::ArrayReserve(ty))
            | Instruction::V_cpu__cpu__ArrayPush(cpu::ArrayPush(ty)) => {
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
    fn legacy_opcode_numbers_are_stable() {
        for (opcode, inst) in [
            (37u16, Instruction::V_cpu__cpu__AddI32(cpu::AddI32)),
            (171, Instruction::V_circuit__circuit__X(circuit::X)),
            (
                201,
                Instruction::V_debugger__debug__Breakpoint(debug::Breakpoint),
            ),
        ] {
            let mut buf = Vec::new();
            write_instruction(&inst, &mut buf).unwrap();
            assert_eq!(buf, opcode.to_le_bytes());
        }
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
    fn rejects_malformed_struct_operands() -> eyre::Result<()> {
        let mut module = compile_program(include_str!("../tests/typed_heap.sst"))?;
        for inst in [
            Instruction::V_cpu__cpu__StructNew(cpu::StructNew(StructLayout {
                struct_id: 0,
                field_count: 99,
            })),
            Instruction::V_cpu__cpu__GetField(cpu::GetField(FieldSlot {
                struct_id: 0,
                slot: 1,
            })),
            Instruction::V_cpu__cpu__ArrayGet(cpu::ArrayGet(Type::array(Type::Struct(1)))),
        ] {
            module.code[0] = inst;
            assert!(module_from_bytes(&module_to_bytes(&module)?).is_err());
        }
        Ok(())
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
