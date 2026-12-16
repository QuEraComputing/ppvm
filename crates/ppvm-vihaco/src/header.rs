// SPDX-FileCopyrightText: 2026 The PPVM Authors
// SPDX-License-Identifier: Apache-2.0

//! Declarations in a PPVM program's `.header` block, collected into the
//! program metadata and a [`PPVMDeviceInfo`].

use crate::device_info::{BackendKind, PPVMDeviceInfo};
use vihaco::module::{ProgramDirective, ProgramHeader, ProgramMetadata, StandardDirective};
use vihaco::{Parse, Type, Value};
use vihaco_parser::Ident;

/// Standard program tables and the device settings collected from SST.
pub type Metadata = ProgramMetadata<Value, Type, PPVMDeviceInfo>;

#[derive(Debug, Clone, PartialEq, Parse)]
#[syntax_class(value)]
pub enum BackendKindSyntax {
    #[pattern = "`tableau`"]
    Tableau,
    #[pattern = "`paulisum`"]
    PauliSum,
    #[pattern = "`lossy_paulisum`"]
    LossyPauliSum,
}

impl From<BackendKindSyntax> for BackendKind {
    fn from(value: BackendKindSyntax) -> Self {
        match value {
            BackendKindSyntax::Tableau => Self::Tableau,
            BackendKindSyntax::PauliSum => Self::PauliSum,
            BackendKindSyntax::LossyPauliSum => Self::LossyPauliSum,
        }
    }
}

/// One directive in a PPVM header block.
#[derive(Debug, Parse)]
#[syntax_class(metadata)]
pub enum HeaderDeclaration {
    #[pattern = "$0"]
    Standard(ProgramDirective<Value, Type>),
    #[pattern = "circuit.n_qubits $0"]
    NumQubits(usize),
    #[pattern = "circuit.coefficient_threshold $0"]
    CoefficientThreshold(f64),
    #[pattern = "circuit.backend $0"]
    Backend(BackendKindSyntax),
    #[pattern = "circuit.observable $0"]
    Observable(Ident),
    #[pattern = "circuit.max_pauli_weight $0"]
    MaxPauliWeight(usize),
}

impl HeaderDeclaration {
    /// Render a directive using its SST spelling, including any function signature.
    pub fn to_source(&self) -> eyre::Result<String> {
        vihaco::Print::to_source(self)
    }
}

impl StandardDirective for HeaderDeclaration {
    type Value = Value;
    type Type = Type;

    fn as_standard(&self) -> Option<&ProgramDirective<Value, Type>> {
        match self {
            Self::Standard(directive) => Some(directive),
            _ => None,
        }
    }
}

/// Collect header directives into program metadata with device info.
///
/// A repeated `circuit.*` directive overwrites the earlier one.
pub fn collect_header(
    declarations: impl IntoIterator<Item = HeaderDeclaration>,
) -> eyre::Result<Metadata> {
    let mut program = ProgramHeader::default();
    let mut info = PPVMDeviceInfo::default();
    for declaration in declarations {
        match declaration {
            HeaderDeclaration::Standard(directive) => program.push(directive),
            HeaderDeclaration::NumQubits(n) => info.n_qubits = n,
            HeaderDeclaration::CoefficientThreshold(t) => info.coefficient_threshold = t,
            HeaderDeclaration::Backend(b) => info.backend = b.into(),
            HeaderDeclaration::Observable(s) => info.observable = Some(s.0),
            HeaderDeclaration::MaxPauliWeight(w) => info.max_pauli_weight = Some(w),
        }
    }
    program.finish(info)
}
