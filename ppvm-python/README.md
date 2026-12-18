[![CI](https://github.com/QuEraComputing/ppvm/actions/workflows/ci.yml/badge.svg)](https://github.com/QuEraComputing/ppvm/actions/workflows/ci.yml)

# ppvm (Python)

**ppvm** (Programmable Pauli Virtual Machine) is a fast quantum circuit simulator with Python bindings backed by a high-performance Rust core.

## Installation

We recommend using [uv](https://docs.astral.sh/uv/) to manage your Python
environment. Install from PyPI:

```bash
uv add bloqade-ppvm
```

Or clone and install locally:

```bash
git clone https://github.com/QuEraComputing/ppvm
cd ppvm
uv sync --project ppvm-python
```

## Quick examples

### Pauli Propagation

```python
from ppvm import PauliSum

state = PauliSum.new(n_qubits=2, terms=["ZZ"])

# Backwards-propagate through a GHZ circuit
state.cnot(0, 1)
state.h(0)

print(state)  # 1.000 * IZ
print(state.overlap_with_zero())
```

### Generalized Stabilizer Tableau

```python
from ppvm import GeneralizedTableau

tab = GeneralizedTableau(n_qubits=2)
tab.h(0)
tab.cnot(0, 1)

r0 = tab.measure(0)
r1 = tab.measure(1)
print(f"Qubit 0: {r0}, Qubit 1: {r1}")  # always correlated
```

## Documentation

Explore the [PPVM guides](https://bloqade.quera.com/docs/run/ppvm/) and [Python API reference](https://bloqade.quera.com/docs/reference/ppvm/stable/generated/ppvm/).

## Examples

- [Trotter simulation](https://bloqade.quera.com/docs/run/ppvm/trotter/) -- Trotterized time evolution of the XZZ Ising chain
- [Magic State Distillation](https://bloqade.quera.com/docs/run/ppvm/magic-state-distillation/) -- 85-qubit MSD circuit with the generalized stabilizer tableau
- [demo/](demo/) -- Benchmarking scripts
