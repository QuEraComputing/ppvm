// SPDX-FileCopyrightText: 2026 The PPVM Authors
// SPDX-License-Identifier: Apache-2.0

//! PPVM's wire opcodes. This module lives alongside the device declarations
//! so construction can use their private field routes.

use super::*;
use std::io::{Read, Write};
use vihaco::instruction::{FromBytes, WriteBytes};
use vihaco::instruction_pat;
use vihaco_circuit_isa::circuit;
use vihaco_cpu::{FieldSlot, StructLayout, cpu};
use vihaco_stdlib::program::program;

// Vihaco provides codecs for Type and numeric words. CPU layouts are
// resolved during lowering, so PPVM also stores their two indices/counts.
trait LayoutBytes: Sized {
    fn write_bytes(&self, w: &mut impl Write) -> eyre::Result<()>;
    fn from_bytes(r: &mut impl Read) -> eyre::Result<Self>;
}

impl LayoutBytes for StructLayout {
    fn write_bytes(&self, w: &mut impl Write) -> eyre::Result<()> {
        self.struct_id.write_bytes(w)?;
        self.field_count.write_bytes(w)
    }

    fn from_bytes(r: &mut impl Read) -> eyre::Result<Self> {
        Ok(Self {
            struct_id: u32::from_bytes(r)?,
            field_count: u32::from_bytes(r)?,
        })
    }
}

impl LayoutBytes for FieldSlot {
    fn write_bytes(&self, w: &mut impl Write) -> eyre::Result<()> {
        self.struct_id.write_bytes(w)?;
        self.slot.write_bytes(w)
    }

    fn from_bytes(r: &mut impl Read) -> eyre::Result<Self> {
        Ok(Self {
            struct_id: u32::from_bytes(r)?,
            slot: u32::from_bytes(r)?,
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

/// A single route and leaf describe both the pattern and the constructor.
/// Wire IDs stay explicit so retiring an instruction never renumbers the rest.
macro_rules! opcode_table {
    ($( $id:literal => $device:ident::$dialect:ident::$leaf:ident $(( $($field:ident: $ty:ident),* ))? ),* $(,)?) => {
        pub(crate) fn write_instruction<W: Write>(inst: &Instruction, w: &mut W) -> eyre::Result<()> {
            match inst {
                $( instruction_pat!($device::$dialect::$leaf($dialect::$leaf $(( $($field),* ))?) in Instruction) => {
                    w.write_all(&($id as u16).to_le_bytes())?;
                    $( $( $field.write_bytes(w)?; )* )?
                } )*
            }
            Ok(())
        }

        #[deny(unreachable_patterns)]
        pub(crate) fn decode<R: Read>(opcode: u16, r: &mut R) -> eyre::Result<Instruction> {
            match opcode {
                $( $id => Ok(PPVM::instruction_at::<field!(PPVM::$device)>()
                    .build($dialect::$leaf $(( $( <$ty>::from_bytes(r)? ),* ))?)), )*
                _ => Err(eyre::eyre!("unknown opcode {opcode}")),
            }
        }

        #[cfg(test)]
        pub(crate) fn every_instruction() -> Vec<Instruction> {
            let mut values = 1u16..;
            let mut next = || values.next().unwrap();
            vec![$( PPVM::instruction_at::<field!(PPVM::$device)>()
                .build($dialect::$leaf $(( $( sample_operand!($ty, next) ),* ))?), )*]
        }
    };
}

opcode_table! {
    // execution::program
    0 => execution::program::Branch(a: u32),
    1 => execution::program::ConditionalBranch(a: u32, b: u32),
    2 => execution::program::Return(a: u32),
    3 => execution::program::IndirectCall,
    4 => execution::program::Call(a: u32, b: u32),
    5 => execution::program::Halt,
    6 => execution::program::LoadI32(a: u32),
    7 => execution::program::LoadI64(a: u32),
    8 => execution::program::LoadU32(a: u32),
    9 => execution::program::LoadU64(a: u32),
    10 => execution::program::LoadF32(a: u32),
    11 => execution::program::LoadF64(a: u32),
    12 => execution::program::LoadBool(a: u32),
    13 => execution::program::StoreI32(a: u32),
    14 => execution::program::StoreI64(a: u32),
    15 => execution::program::StoreU32(a: u32),
    16 => execution::program::StoreU64(a: u32),
    17 => execution::program::StoreF32(a: u32),
    18 => execution::program::StoreF64(a: u32),
    19 => execution::program::StoreBool(a: u32),
    20 => execution::program::Dup,
    21 => execution::program::ConstI32(a: u64),
    22 => execution::program::ConstI64(a: u64),
    23 => execution::program::ConstU32(a: u64),
    24 => execution::program::ConstU64(a: u64),
    25 => execution::program::ConstF32(a: u64),
    26 => execution::program::ConstF64(a: u64),
    27 => execution::program::ConstBool(a: u64),
    28 => execution::program::ConstString(a: u64),
    29 => execution::program::ConstFunctionRef(a: u64),
    // cpu::cpu
    33 => cpu::cpu::HeapDealloc,
    37 => cpu::cpu::AddI32,
    38 => cpu::cpu::AddF32,
    39 => cpu::cpu::AddI64,
    40 => cpu::cpu::AddU32,
    41 => cpu::cpu::AddU64,
    42 => cpu::cpu::AddF64,
    43 => cpu::cpu::SubI32,
    44 => cpu::cpu::SubI64,
    45 => cpu::cpu::SubU32,
    46 => cpu::cpu::SubU64,
    47 => cpu::cpu::SubF32,
    48 => cpu::cpu::SubF64,
    49 => cpu::cpu::MulI32,
    50 => cpu::cpu::MulI64,
    51 => cpu::cpu::MulU32,
    52 => cpu::cpu::MulU64,
    53 => cpu::cpu::MulF32,
    54 => cpu::cpu::MulF64,
    55 => cpu::cpu::DivI32,
    56 => cpu::cpu::DivI64,
    57 => cpu::cpu::DivU32,
    58 => cpu::cpu::DivU64,
    59 => cpu::cpu::DivF32,
    60 => cpu::cpu::DivF64,
    61 => cpu::cpu::RemI32,
    62 => cpu::cpu::RemI64,
    63 => cpu::cpu::RemU32,
    64 => cpu::cpu::RemU64,
    65 => cpu::cpu::RemF32,
    66 => cpu::cpu::RemF64,
    67 => cpu::cpu::NegI32,
    68 => cpu::cpu::NegI64,
    69 => cpu::cpu::NegF32,
    70 => cpu::cpu::NegF64,
    71 => cpu::cpu::ShlI32,
    72 => cpu::cpu::ShlI64,
    73 => cpu::cpu::ShlU32,
    74 => cpu::cpu::ShlU64,
    75 => cpu::cpu::ShrI32,
    76 => cpu::cpu::ShrI64,
    77 => cpu::cpu::ShrU32,
    78 => cpu::cpu::ShrU64,
    79 => cpu::cpu::RolI32,
    80 => cpu::cpu::RolI64,
    81 => cpu::cpu::RolU32,
    82 => cpu::cpu::RolU64,
    83 => cpu::cpu::RorI32,
    84 => cpu::cpu::RorI64,
    85 => cpu::cpu::RorU32,
    86 => cpu::cpu::RorU64,
    87 => cpu::cpu::BitAndI32,
    88 => cpu::cpu::BitAndI64,
    89 => cpu::cpu::BitAndU32,
    90 => cpu::cpu::BitAndU64,
    91 => cpu::cpu::BitOrI32,
    92 => cpu::cpu::BitOrI64,
    93 => cpu::cpu::BitOrU32,
    94 => cpu::cpu::BitOrU64,
    95 => cpu::cpu::BitXorI32,
    96 => cpu::cpu::BitXorI64,
    97 => cpu::cpu::BitXorU32,
    98 => cpu::cpu::BitXorU64,
    99 => cpu::cpu::Not,
    100 => cpu::cpu::And,
    101 => cpu::cpu::Or,
    102 => cpu::cpu::Xor,
    103 => cpu::cpu::EqI32,
    104 => cpu::cpu::EqI64,
    105 => cpu::cpu::EqU32,
    106 => cpu::cpu::EqU64,
    107 => cpu::cpu::EqF32,
    108 => cpu::cpu::EqF64,
    109 => cpu::cpu::NeI32,
    110 => cpu::cpu::NeI64,
    111 => cpu::cpu::NeU32,
    112 => cpu::cpu::NeU64,
    113 => cpu::cpu::NeF32,
    114 => cpu::cpu::NeF64,
    115 => cpu::cpu::LtI32,
    116 => cpu::cpu::LtI64,
    117 => cpu::cpu::LtU32,
    118 => cpu::cpu::LtU64,
    119 => cpu::cpu::LtF32,
    120 => cpu::cpu::LtF64,
    121 => cpu::cpu::GtI32,
    122 => cpu::cpu::GtI64,
    123 => cpu::cpu::GtU32,
    124 => cpu::cpu::GtU64,
    125 => cpu::cpu::GtF32,
    126 => cpu::cpu::GtF64,
    127 => cpu::cpu::LeI32,
    128 => cpu::cpu::LeI64,
    129 => cpu::cpu::LeU32,
    130 => cpu::cpu::LeU64,
    131 => cpu::cpu::LeF32,
    132 => cpu::cpu::LeF64,
    133 => cpu::cpu::GeI32,
    134 => cpu::cpu::GeI64,
    135 => cpu::cpu::GeU32,
    136 => cpu::cpu::GeU64,
    137 => cpu::cpu::GeF32,
    138 => cpu::cpu::GeF64,
    // circuit::circuit
    139 => circuit::circuit::XMany,
    140 => circuit::circuit::YMany,
    141 => circuit::circuit::ZMany,
    142 => circuit::circuit::HMany,
    143 => circuit::circuit::SMany,
    144 => circuit::circuit::SAdjMany,
    145 => circuit::circuit::TMany,
    146 => circuit::circuit::TAdjMany,
    147 => circuit::circuit::SqrtXMany,
    148 => circuit::circuit::SqrtXAdjMany,
    149 => circuit::circuit::SqrtYMany,
    150 => circuit::circuit::SqrtYAdjMany,
    151 => circuit::circuit::ResetMany,
    152 => circuit::circuit::MeasureMany,
    153 => circuit::circuit::CNOTMany,
    154 => circuit::circuit::CZMany,
    155 => circuit::circuit::RXMany,
    156 => circuit::circuit::RYMany,
    157 => circuit::circuit::RZMany,
    158 => circuit::circuit::DepolarizeMany,
    159 => circuit::circuit::LossMany,
    160 => circuit::circuit::RXXMany,
    161 => circuit::circuit::RYYMany,
    162 => circuit::circuit::RZZMany,
    163 => circuit::circuit::Depolarize2Many,
    164 => circuit::circuit::U3Many,
    165 => circuit::circuit::PauliErrorMany,
    166 => circuit::circuit::CorrelatedLossMany,
    167 => circuit::circuit::TwoQubitPauliErrorMany,
    168 => circuit::circuit::TwoQubitPauliError,
    169 => circuit::circuit::Truncate,
    170 => circuit::circuit::Trace,
    171 => circuit::circuit::X,
    172 => circuit::circuit::Y,
    173 => circuit::circuit::Z,
    174 => circuit::circuit::H,
    175 => circuit::circuit::SqrtXAdj,
    176 => circuit::circuit::SqrtX,
    177 => circuit::circuit::SqrtYAdj,
    178 => circuit::circuit::SqrtY,
    179 => circuit::circuit::SAdj,
    180 => circuit::circuit::S,
    181 => circuit::circuit::CNOT,
    182 => circuit::circuit::CZ,
    183 => circuit::circuit::TAdj,
    184 => circuit::circuit::T,
    185 => circuit::circuit::RXX,
    186 => circuit::circuit::RYY,
    187 => circuit::circuit::RZZ,
    188 => circuit::circuit::RX,
    189 => circuit::circuit::RY,
    190 => circuit::circuit::RZ,
    191 => circuit::circuit::U3,
    192 => circuit::circuit::Measure,
    193 => circuit::circuit::Reset,
    194 => circuit::circuit::R,
    195 => circuit::circuit::Loss,
    196 => circuit::circuit::CorrelatedLoss,
    197 => circuit::circuit::PauliError,
    198 => circuit::circuit::Depolarize2,
    199 => circuit::circuit::Depolarize,
    200 => circuit::circuit::Leakage,
    // debugger::debug
    201 => debugger::debug::Breakpoint,
    // Typed heap (v5). Retired IDs 30–32 and 34–36 stay reserved.
    202 => cpu::cpu::ArrayNew(ty: Type, count: u32),
    203 => cpu::cpu::ArrayGet(ty: Type),
    204 => cpu::cpu::ArraySet(ty: Type),
    205 => cpu::cpu::ArrayReserve(ty: Type),
    206 => cpu::cpu::ArrayPush(ty: Type),
    207 => cpu::cpu::ArrayLen,
    208 => cpu::cpu::StructNew(layout: StructLayout),
    209 => cpu::cpu::GetField(field: FieldSlot),
    210 => cpu::cpu::SetField(field: FieldSlot),
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        bytecode::{module_from_bytes, module_to_bytes},
        compile_program,
    };

    #[test]
    fn legacy_opcode_numbers_are_stable() {
        for (opcode, inst) in [
            (
                37u16,
                PPVM::instruction_at::<field!(PPVM::cpu)>().build(cpu::AddI32),
            ),
            (
                171,
                PPVM::instruction_at::<field!(PPVM::circuit)>().build(circuit::X),
            ),
            (
                201,
                PPVM::instruction_at::<field!(PPVM::debugger)>().build(debug::Breakpoint),
            ),
        ] {
            let mut buf = Vec::new();
            write_instruction(&inst, &mut buf).unwrap();
            assert_eq!(buf, opcode.to_le_bytes());
        }
    }

    #[test]
    fn rejects_malformed_struct_operands() -> eyre::Result<()> {
        let mut module = compile_program(include_str!("../../tests/typed_heap.sst"))?;
        let cpu = PPVM::instruction_at::<field!(PPVM::cpu)>();
        for inst in [
            cpu.build(cpu::StructNew(StructLayout {
                struct_id: 0,
                field_count: 99,
            })),
            cpu.build(cpu::GetField(FieldSlot {
                struct_id: 0,
                slot: 1,
            })),
            cpu.build(cpu::ArrayGet(Type::array(Type::Struct(1)))),
        ] {
            module.code[0] = inst;
            assert!(module_from_bytes(&module_to_bytes(&module)?).is_err());
        }
        Ok(())
    }
}
