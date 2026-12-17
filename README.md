# gamma256: High-Precision Gamma Function Library

A no-std Rust library for computing gamma functions and related mathematical functions with arbitrary precision using `astro-float` for BigFloat arithmetic.

This library is currently a work in progress under active development and is not yet ready for production use.

## Overview

**gamma256** provides accurate implementations of the gamma function family in a no-std environment, making it suitable for embedded systems and environments with strict memory/resource constraints. The library leverages:

- **astro-float** for high-precision BigFloat arithmetic
- **Spouge approximation** (a=390) for gamma, reciprocal gamma and log-gamma function computations
- **Euler-Maclaurin approximation** for digamma, trigamma, tetragamma, pentagamma, and polygamma functions.
- **Kahan summation** for numerically stable accumulation
- **Arbitrary precision support** up to 256-bit precision (and beyond via BigFloat)

## Core Functionality

### Primary Functions

- **`gamma(z)`** - Complex gamma function
- **`rgamma(z)`** - Reciprocal gamma function (1/Γ(z))
- **`loggamma(z)`** - Complex logarithm of gamma function
- **`digamma(z)`** - First derivative of log-gamma (ψ(z))
- **`trigamma(z)`** - Second derivative of log-gamma (ψ'(z))
- **`polygamma(n, z)`** - n-th polygamma function

### Precision Variants

- **256-bit variants** (`gamma256`, `rgamma256`, `loggamma256`)
- **1024-bit variants** (`gamma1024`, `rgamma1024`, `loggamma1024`)

`gamma1024` (also used by `gamma256`) evaluates negative-real-part inputs
using the reflection formula, with scaled complex sine for large imaginary
parts. Non-positive integer poles and non-finite inputs return errors.
Results outside the BigFloat representation can also return an error.

## Project Structure

```text
gamma256/
├── src/
│   ├── lib.rs                      # Library root with module declarations
│   ├── config.rs                   # Configuration and global settings
│   ├── logging.rs                  # Logging macros
│   ├── bigfloat_to_f256.rs         # Type conversion utilities
│   ├── gamma/                      # Gamma function implementations
│   │   ├── mod.rs
│   │   ├── gamma.rs                # Main gamma function module (1278 lines)
│   │   └── gamma/
│   │       └── gamma.rs            # Implementation details
│   ├── polygamma_functions.rs      # Polygamma functions (digamma, trigamma, etc.)
│   ├── primitives/                 # Type definitions
│   │   ├── mod.rs
│   │   ├── primitives.rs
│   │   └── primitives/
│   │       └── primitives.rs       # Complex numbers, BigFloat wrappers
│   ├── coefficients/               # Precomputed coefficients
│   │   ├── mod.rs
│   │   ├── coefficients.rs         # Spouge coefficients
│   │   └── bernoulli.rs            # Bernoulli numbers
│   ├── summation/                  # Numerical algorithms
│   │   ├── mod.rs
│   │   └── summation.rs            # Kahan summation
│   └── error/                      # Error handling
│       ├── mod.rs
│       ├── error/
│       │   ├── mod.rs
│       │   └── types.rs            # Error types
├── tests/                          # Integration tests
│   ├── test_loggamma.rs
│   ├── test_bernoulli.rs
│   ├── test_digamma_reflection.rs
│   ├── test_loggamma_debug.rs
│   └── helpers_reference.rs
├── examples/                       # Usage examples
├── scripts/
│   ├── GammaGen/                   # Code generation utilities
│   └── ...
├── test-gen/                       # Test generation tools
├── Cargo.toml                      # Package manifest
└── docs/                           # Documentation files
    ├── README.md
    ├── NAMING_SUMMARY.md
    ├── CHEAT_SHEET.txt
    ├── NAMING_DECISION_TREE.txt
    ├── TEST_NAMING_CONVENTION_GUIDE.md
    ├── EXAMPLE_TEST_IMPLEMENTATIONS.rs
    └── FILES_GUIDE.txt
```

## Getting Started

### Dependencies

```toml
[dependencies]
astro-float = "0.9.6"
num-complex = "0.4.6"
f256 = "0.11.3"
num-traits = "0.2.19"
num-rational = "0.4.2"
```

### Basic Usage

By default, the library remains `no_std` and computes Spouge coefficients for
each gamma or log-gamma evaluation. Enable the optional `std` feature to compute
the coefficients lazily once and share them across calls and threads:

```toml
[dependencies]
gamma256 = { version = "0.1.0", features = ["std"] }
```

The first initialization error, if any, is retained and returned by subsequent
calls. This feature does not cache Bernoulli numbers or enable parallel
evaluation.

```rust
use gamma256::gamma::gamma::loggamma;
use gamma256::primitives::primitives::primitives::ComplexBigFloat;
use astro_float::BigFloat;

fn main() -> gamma256::error::GammaResult<()> {
    let z = ComplexBigFloat {
        re: BigFloat::from_f64(2.5, 256),
        im: BigFloat::from_f64(0.0, 256),
    };
    
    let result = loggamma(z)?;
    println!("log(Γ(2.5)) ≈ {}", result.re);
    Ok(())
}
```

## Testing

The project includes comprehensive test suites covering:

- **Basic mathematical identities** - Γ(n) = (n-1)!, etc.
- **Fractional arguments** - Γ(0.5), Γ(1.5), etc.
- **Complex arguments** - Properties in the complex plane
- **Property-based tests** - Stratified coverage across regions
- **Pole behavior** - Accuracy near singularities
- **Reference values** - SciPy validation

### Running Tests

```bash
# All tests
cargo test

# Specific test module
cargo test --lib gamma::gamma::tests

# Julia reference test with coefficient caching
cargo test --lib --features std test_gamma_with_julia_reference

# Property-based tests (requires --ignored)
cargo test --lib prop_test_ -- --ignored

# With output
cargo test -- --nocapture
```

## Configuration

Global precision and rounding modes are configured in [config.rs](/Users/darrinjamessneddon/Developer/draft_open_source_projects/gamma256/src/config.rs):

```rust
pub const WORKING_PRECISION: usize = 256;  // bits of precision
pub const ROUNDING_MODE: RoundingMode = RoundingMode::ToEven;
```

## Documentation Files

- **[NAMING_SUMMARY.md](NAMING_SUMMARY.md)** - Naming conventions overview
- **[NAMING_DECISION_TREE.txt](NAMING_DECISION_TREE.txt)** - Decision guide for naming
- **[CHEAT_SHEET.txt](CHEAT_SHEET.txt)** - Quick reference
- **[TEST_NAMING_CONVENTION_GUIDE.md](TEST_NAMING_CONVENTION_GUIDE.md)** - Test naming rules
- **[EXAMPLE_TEST_IMPLEMENTATIONS.rs](EXAMPLE_TEST_IMPLEMENTATIONS.rs)** - Annotated test examples
- **[FILES_GUIDE.txt](FILES_GUIDE.txt)** - File organization guide

## Implementation Notes

### Numerical Stability

- Kahan summation reduces floating-point errors in accumulation
- Adaptive precision near poles improves accuracy at singularities
- Complex logarithm uses principal branch (-π < arg(z) ≤ π)

### Algorithm Reference

- **Spouge Approximation**: Fast, stable gamma computation
- **Euler-Maclaurin Formula**: Polygamma function acceleration
- **Reflection Formulas**: Properties for negative arguments

## Error Handling

The library provides structured error handling through the `Error` enum:

```rust
pub enum Error {
    Math(MathError),
    Precision(PrecisionError),
    Domain(DomainError),
}
```

All public functions return `GammaResult<T>` (alias for `Result<T, Error>`).

## Performance Considerations

- Precision trades speed for accuracy; 256-bit is a typical sweet spot
- Pole-adjacent computation uses adaptive precision (slower but more accurate)
- Precomputed coefficients (Spouge, Bernoulli) are stored to avoid recalculation

## Contributing

When extending this library:

1. Follow naming conventions in [NAMING_DECISION_TREE.txt](NAMING_DECISION_TREE.txt)
2. Add tests following [TEST_NAMING_CONVENTION_GUIDE.md](TEST_NAMING_CONVENTION_GUIDE.md)
3. Refer to [FILES_GUIDE.txt](FILES_GUIDE.txt) for module organization
4. Run `cargo test` before committing

## License

See LICENSE file in repository root.

## References

- astro-float documentation: <https://docs.rs/astro-float/>
- Spouge approximation: <https://en.wikipedia.org/wiki/Spouge%27s_approximation>
- Polygamma functions: <https://dlmf.nist.gov/5/15/>
