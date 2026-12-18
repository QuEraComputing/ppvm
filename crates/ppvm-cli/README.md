# ppvm-cli

Command-line front-end for the Programmable Pauli Virtual Machine. Parses,
dumps, runs, and steps through `.sst` programs (and their compiled `.ssb`
bytecode).

## Install

From the repository root, install the CLI with

```sh
cargo install --path crates/ppvm-cli
```

This builds the release binary and copies it to `~/.cargo/bin/ppvm`. As long as
`~/.cargo/bin` is on your `PATH`, you can then invoke `ppvm` from anywhere.

During development, run the following from `crates/ppvm-cli`.

```sh
cargo run -p ppvm-cli -- run examples/ghz.sst
```

## Interactive TUI

Running `ppvm` with no subcommand launches an interactive terminal UI:

- `ppvm` — start an empty session; type `device N` then gate ops
  (`h 0`, `cnot 0 1`, `measure 0`, `rx 0 0.5`, …).
- `ppvm program.sst` — open the program paused at the first instruction.

Inside the TUI:

- **Gate ops** (bare tokens) apply to the live tableau; measurement outcomes
  echo as `=> bits`.
- **`:load <file>`** (re)loads a program; **`:reset`** restarts it.
- **Enter on an empty line** steps one instruction; **`:c`** continues to the
  next breakpoint or the end; authored `breakpoint` instructions pause.
- At a breakpoint you can inject gate ops — they update the state and stepping
  resumes exactly where it paused.
- **`:q`**, **Esc**, or **Ctrl-C** (on an empty line) exits.

The state panel shows the tableau; the bottom band shows the measurement
record.

## Run

`run` executes a program for one or more shots and prints the measurement
results. The example [`examples/ghz.sst`](examples/ghz.sst) prepares a 3-qubit
GHZ state and measures every qubit, so each shot reads `000` or `111`:

```sh
$ ppvm run examples/ghz.sst
000
```

Each shot is printed as a single flat bit string — `0`/`1`, with a lost qubit
shown as `2` — and shots are separated by newlines. Use `-s`/`--shots` to run
more than one:

```sh
$ ppvm run examples/ghz.sst --shots 5
000
000
111
000
111
```

Other options:

- `-t`/`--threads <N>` — run shots across `N` threads. More than one enables
  parallel execution (defaults to 1).
- `--seed <N>` — seed the RNG for reproducible results. The same seed yields the
  same shots regardless of the thread count.
- `-o`/`--output <FILE>` — write the results to a file (one shot per line)
  instead of stdout.
- `-f debug` — print the raw record for every shot instead of bit strings.
- `-q`/`--quiet` — run without printing anything.

```sh
$ ppvm run examples/ghz.sst --shots 2 -f debug
[[[Zero], [Zero], [Zero]], [[One], [One], [One]]]

$ ppvm run examples/ghz.sst --shots 1000 --threads 8 -o results.txt
Results written to results.txt
```

## Parse and dump

Use `ppvm parse examples/ghz.sst` to inspect SST v2 directives, the instruction
count and symbol addresses. See the [SST migration guide](../ppvm-vihaco/README.md#sst-migration)
for converting v1 source and reading older bytecode. New dumps use PPVM bytecode v5.

`dump` compiles a `.sst` program to `.ssb` bytecode. With no `-o`, it writes
next to the input (`ghz.sst` → `ghz.ssb`):

```sh
$ ppvm dump examples/ghz.sst
Bytecode written to examples/ghz.ssb
```

`run` auto-detects the format from the file's contents, so the bytecode runs the
same way as the source:

```sh
$ ppvm run examples/ghz.ssb
000
```

`dump` refuses to overwrite an existing file unless you pass `-f`/`--force`.

## Debug

`debug` steps through a program interactively. At each pause it prints the
program counter, the next instruction, and the measurements so far, then waits
for a command (type the letter and press Enter; a bare Enter steps):

- `s` — step one instruction
- `c` — continue to the next breakpoint (or the end)
- `q` — quit

By default it pauses at `breakpoint` instructions in the program. Add one
wherever you want execution to stop. Save this example as `program.sst`.

```text
sst v2

.section ppvm
.header
    circuit.n_qubits 1
    .file "program.sst"
    .func @main(), locals 0
    .entry @main
.text
@main:
    debugger::debug::breakpoint
    execution::program::const_u64 0
    circuit::circuit::measure
    execution::program::ret 0
```

```sh
$ printf 's\nc\n' | ppvm debug program.sst
-- breakpoint hit --
pc=1  next: execution::program::const_u64 0
measurements:
> s step | c continue | q quit: pc=2  next: circuit::circuit::measure
measurements:
> s step | c continue | q quit: Program finished.
Measurements: 0
```

The debugger and TUI show the device, dialect and instruction name.
Operands are runtime values, so a symbolic branch shows its resolved
address and a string literal shows its table index.

To step through a program that has no breakpoints, pass `-b`/`--break-at-start`
to pause before the very first instruction:

```sh
$ ppvm debug examples/ghz.sst -b
pc=0  next: execution::program::const_u64 0
measurements:
> s step | c continue | q quit:
```

Batch `run` ignores `breakpoint` instructions entirely, so the same file still
runs straight through with `ppvm run`.
