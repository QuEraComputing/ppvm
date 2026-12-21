# ppvm-vihaco

Run [vihaco](https://crates.io/crates/vihaco) circuit programs on the ppvm simulators.

It parses and compiles `.sst` programs to `.ssb` bytecode, and runs either form. `run_shots` runs many independent shots of a compiled program; with the optional `rayon` feature the shots run in parallel. This is the library behind the `ppvm` command-line tool in `ppvm-cli`.

Part of [ppvm](https://github.com/QuEraComputing/ppvm), the Programmable Pauli Virtual Machine.

## Usage

```sh
cargo add ppvm-vihaco
```

- [Documentation](https://bloqade.quera.com/docs/run/ppvm/)
- [API reference](https://bloqade.quera.com/docs/reference/ppvm/stable/generated/rust/ppvm_vihaco/)

## SST migration

With vihaco 0.9, ppvm reads SST v2. Save this example as `measure_zero.sst`.
Running `ppvm run measure_zero.sst` prints `0`.

```text
sst v2

.section ppvm
.header
    circuit.n_qubits 1
    .file "measure_zero.sst"
    .func @main(), locals 0
    .entry @main
.text
@main:
    execution::program::const_u64 0
    circuit::circuit::measure
    execution::program::ret 0
```

To convert a v1 program, keep a copy of the source and apply these changes.

| SST v1 | SST v2 |
| --- | --- |
| `sst v1` with nested `.section(root):` and `.section(ppvm):` | `sst v2` followed by `.section ppvm`. Remove the closing markers. |
| `.header(ppvm):` and `circuit.n_qubits 1;` | `.header` and `circuit.n_qubits 1` on separate lines. Use one directive per line. |
| `metadata { ... }` with string indices and address ranges | Write `.file`, one `.func` per function and `.entry @main`. Preserve parameter types, return types and local counts. The loader derives addresses and interns string literals. |
| `.text(ppvm):`, `fn @main() { ... }` and `label @done` | Use `.text`, `@main:` and `@done:`. Remove braces. Symbols share one section-wide namespace and take no instruction slots. |
| `// comment` | `; comment` |

Keep the order of instructions. A branch can target any symbol, while a
symbolic call needs a matching `.func` declaration. Use `ppvm parse` to check
the symbol addresses, then `ppvm run` to check the result.

For legacy heap programs, choose the element type explicitly. For example,
use `cpu::cpu::array_new u64, 2` for two unsigned words and
`cpu::cpu::array_get u64` to read an element. Replace hard-coded heap handles
with references returned by allocation. See the [typed heap example](tests/typed_heap.sst)
for an array of structs and direct and indirect calls.

### Compiled files

| PPVM bytecode | Support |
| --- | --- |
| v3 | Reads compatible programs. Legacy heap instructions and metadata that cannot be represented as section-wide symbols require source conversion. |
| v4 | Reserved for an earlier prototype. Recompile from SST v2. |
| v5 | Current reader and writer. Stores function declarations, struct definitions, symbols and typed operands. |

Run `ppvm dump measure_zero.sst -o measure_zero.v5.ssb` to create a new
file. Keep the original for older ppvm versions. As before, the bytecode
writer rejects nonempty constant pools and source-symbol tables.

### Rust callers

`parse_program` returns a `ParsedProgram` with `header`, `code` and `symbols`.
Function declarations live in the header. `collect_header` returns metadata
with the device configuration in `extra`. In compiled modules, `symbols`
replaces `labels` and includes function names. `main_function` indexes the
function table, while a symbol's `address` indexes the instruction stream.

## License

Apache-2.0. See [LICENSE](https://github.com/QuEraComputing/ppvm/blob/main/LICENSE) and [NOTICE](https://github.com/QuEraComputing/ppvm/blob/main/NOTICE).
