# Test Naming Convention Guide

## Overview

This guide establishes consistent naming conventions for all tests in the gamma256 project. Following these conventions makes tests easier to read, maintain, and discover.

## Test File Organization

### File Naming

Test files follow a consistent pattern in the `tests/` directory:

```
tests/
├── test_<function>.rs              # Main test file for a function
│   ├── test_loggamma.rs
│   ├── test_bernoulli.rs
│   ├── test_digamma_reflection.rs
│   ├── test_loggamma_debug.rs
│   └── test_rgamma_adaptive.rs
│
└── helpers_<purpose>.rs            # Helper utilities and fixtures
    ├── helpers_reference.rs         # Reference implementations
    └── helpers_common.rs            # Shared test utilities
```

**Rules:**
- Use `test_<function>.rs` for testing a specific function
- Use `helpers_<purpose>.rs` for shared test infrastructure
- Filename matches the primary function being tested
- Keep related tests in one file when they test the same function

---

## Test Function Naming

### Basic Pattern

```rust
#[test]
fn test_<function>_<scenario>() {
    // test body
}
```

**Components:**
- **Prefix:** `test_` (required for Rust #[test] attribute)
- **Function name:** Name of the function being tested (e.g., `loggamma`, `bernoulli`)
- **Scenario:** What specific behavior or case is being tested

### Scenario Naming

Scenarios describe the specific condition or category being tested:

| Scenario | Usage | Example |
|----------|-------|---------|
| `basic_values` | Fundamental test cases | `test_loggamma_basic_values()` |
| `fractional_values` | Fractional inputs | `test_loggamma_fractional_values()` |
| `larger_values` | Large input values | `test_loggamma_larger_values()` |
| `negative_values` | Negative inputs | `test_loggamma_negative_values()` |
| `complex_values` | Complex number inputs | `test_loggamma_complex_values()` |
| `edge_cases` | Boundary conditions | `test_bernoulli_edge_cases()` |
| `symmetry` | Mathematical symmetry properties | `test_digamma_reflection_symmetry()` |
| `accuracy` | Precision/tolerance testing | `test_bernoulli_computation_accuracy()` |
| `convergence` | Algorithm convergence | `test_rgamma_convergence()` |
| `adaptive_precision` | Precision adaptation behavior | `test_rgamma_adaptive_precision_at_poles()` |
| `error_handling` | Error conditions | `test_gamma_error_handling()` |
| `reference_comparison` | Against known values | `test_loggamma_reference_comparison()` |

### Full Example Names

```rust
// Basic mathematical properties
test_loggamma_basic_values()
test_loggamma_fractional_values()
test_loggamma_larger_values()

// Complex number tests
test_loggamma_complex_values()
test_rgamma_complex_plane_coverage()

// Algorithm behavior
test_bernoulli_computation_accuracy()
test_rgamma_adaptive_precision_at_poles()
test_digamma_reflection_symmetry()

// Error cases
test_gamma_error_handling()
test_rgamma_convergence_failure()

// Properties and identities
test_gamma_identity_factorial()
test_polygamma_property_linear_combination()
```

---

## Test Structure Template

### Standard Test Structure

```rust
#[test]
fn test_loggamma_fractional_values() -> GammaResult<()> {
    // 1. Setup: Define test cases
    let test_cases: Vec<(f64, f64)> = vec![
        (0.25, 1.2880225246980774),
        (0.75, 0.20328095143129526),
        (1.25, -0.09827183642181311),
    ];

    // 2. Report: Print test category
    println!("\n=== Fractional Values Test ===");
    
    // 3. Execute: Run test logic
    for (x, expected) in test_cases {
        let result = loggamma(create_complex(x, 0.0))?;
        let tolerance = 1e-10_f64 * expected.abs().max(1e-10);
        
        // 4. Verify: Check result
        if approx_equal(&result.re, expected, tolerance) {
            println!("✓ loggamma({}) ≈ {:?} (expected {})", x, result.re, expected);
        } else {
            println!("✗ loggamma({}) failed check", x);
            // Could assert! or return Err(...) here
        }
    }
    
    // 5. Return: OK or error
    Ok(())
}
```

### Key Sections

1. **Setup** - Initialize test data, create fixtures
2. **Report** - Use `println!()` to describe test phase
3. **Execute** - Run the function being tested
4. **Verify** - Check assertions or comparisons
5. **Return** - Return `Ok(())` or error

---

## Naming Conventions by Test Type

### 1. Property-Based Tests

```rust
#[test]
#[ignore]  // Property tests often run with --ignored flag
fn prop_test_<function>_<property>() {
    // Uses proptest or test-strategy for parameterized testing
}

Examples:
prop_test_gamma_regular_region()
prop_test_rgamma_imaginary_plane()
prop_test_loggamma_continuity()
```

**Convention:**
- Prefix: `prop_test_` (indicates property-based testing)
- Include `#[ignore]` for optional/extended testing
- Property name in scenario (e.g., `continuity`, `positive_imaginary_plane`)

### 2. Reference Comparison Tests

```rust
#[test]
fn test_<function>_<reference>_comparison() {
    // Compare against scipy, mathematica, or other authoritative source
}

Examples:
test_loggamma_scipy_comparison()
test_bernoulli_scipy_validation()
test_digamma_reference_values()
```

**Convention:**
- Include reference source in name (scipy, reference, etc.)
- Use `comparison` or `validation` to indicate comparison testing

### 3. Edge Case Tests

```rust
#[test]
fn test_<function>_edge_cases() -> GammaResult<()> {
    // Test boundary conditions: zeros, poles, infinities
}

Examples:
test_gamma_edge_cases()
test_loggamma_zero_handling()
test_bernoulli_pole_behavior()
```

**Convention:**
- Use `edge_cases` for multiple boundary conditions
- Use `<specific_condition>` for specific boundaries

### 4. Error Handling Tests

```rust
#[test]
fn test_<function>_error_<condition>() {
    // Test that function properly errors on invalid input
}

Examples:
test_gamma_error_pole_detection()
test_rgamma_error_overflow_handling()
test_bernoulli_error_precision_exceeded()
```

**Convention:**
- Prefix scenario with `error_`
- Include the error condition

### 5. Numerical Accuracy Tests

```rust
#[test]
fn test_<function>_<input_type>_accuracy() -> GammaResult<()> {
    // Test accuracy against known values
}

Examples:
test_loggamma_fractional_accuracy()
test_bernoulli_coefficient_accuracy()
test_rgamma_complex_accuracy()
```

**Convention:**
- Use `accuracy` to indicate precision testing
- Include input type (fractional, complex, etc.)

---

## Test Helper Naming

### Helper Function Naming

```rust
// Create test data
fn create_complex(re: f64, im: f64) -> ComplexBigFloat { }
fn create_test_cases() -> Vec<(f64, f64)> { }

// Utility functions
fn approx_equal(a: &BigFloat, b: f64, tolerance: f64) -> bool { }
fn tolerance_for_value(value: f64, relative_tol: f64) -> f64 { }

// Reference implementations
fn reference_gamma(z: f64) -> f64 { }
fn reference_loggamma(z: f64) -> f64 { }
```

**Convention:**
- Descriptive name describing what it does
- Prefix `create_` for test data builders
- Prefix `reference_` for authoritative implementations
- Use `approx_` for approximate/tolerance operations

### Test Constant Naming

```rust
const WORKING_PRECISION: usize = 256;
const TOLERANCE_THRESHOLD: f64 = 1e-10;
const REFERENCE_VALUES: &[(&str, f64)] = &[
    ("log_gamma(0.5)", 0.5723649429247),
    ("log_gamma(1.0)", 0.0),
];
```

**Convention:**
- Use `UPPER_SNAKE_CASE` for test constants
- Descriptive names (TOLERANCE_THRESHOLD, not TOL)
- Group related constants

---

## Output and Logging in Tests

### Standard Test Output Format

```rust
#[test]
fn test_loggamma_fractional_values() -> GammaResult<()> {
    println!("\n=== Fractional Values Test ===");
    
    for (x, expected) in test_cases {
        let result = loggamma(create_complex(x, 0.0))?;
        
        if check_pass {
            println!("✓ loggamma({}) ≈ {} (expected {})", x, result.re, expected);
        } else {
            println!("✗ loggamma({}) failed: got {}, expected {}", x, result.re, expected);
        }
    }
    
    Ok(())
}
```

### Output Symbols

- **✓** (checkmark) - Test case passed
- **✗** (X mark) - Test case failed
- **===** (section delimiter) - Test phase header

### Logging Best Practices

```rust
// Good: Descriptive section headers
println!("\n=== Fractional Values Test ===");
println!("Testing basic identities...");

// Good: Include input and output
println!("✓ loggamma({}) ≈ {:?} (expected {})", x, result.re, expected);

// Good: Show why failure occurred
println!("✗ gamma({}) exceeded tolerance: diff = {:.2e}", x, diff);

// Avoid: Cryptic or minimal output
println!("Test passed");     // ✗ Not descriptive
println!("x={}, y={}", x, y); // ✗ No context
```

---

## Special Test Attributes

### Common Attributes

```rust
// Standard test
#[test]
fn test_loggamma_basic_values() { }

// Ignored/optional test (run with --ignored)
#[test]
#[ignore]
fn prop_test_gamma_regular_region() { }

// Should panic test
#[test]
#[should_panic(expected = "pole")]
fn test_gamma_pole_panic() { }

// Parameterized test (using proptest)
#[test]
fn prop_test_loggamma_continuity() {
    proptest!(|(x in 0.1_f64..10.0_f64)| {
        // test body
    });
}
```

### Naming with Attributes

```rust
// Ignored property test
#[test]
#[ignore]
fn prop_test_<function>_<property>() { }

// Should panic test
#[test]
#[should_panic]
fn test_<function>_<error_scenario>_panics() { }
```

---

## Example Test Suite

Here's a complete example test file showing all naming conventions:

```rust
/// Test suite for loggamma function
/// Reference values generated using SciPy's loggamma function

use gamma256::gamma::gamma::loggamma;
use gamma256::primitives::primitives::primitives::ComplexBigFloat;
use gamma256::error::GammaResult;
use astro_float::BigFloat;

const WORKING_PRECISION: usize = 256;

// === HELPER FUNCTIONS ===

fn create_complex(re: f64, im: f64) -> ComplexBigFloat {
    ComplexBigFloat {
        re: BigFloat::from_f64(re, WORKING_PRECISION),
        im: BigFloat::from_f64(im, WORKING_PRECISION),
    }
}

fn approx_equal(a: &BigFloat, b: f64, tolerance: f64) -> bool {
    // Implementation...
    true
}

fn tolerance_for_value(value: f64, relative_tol: f64) -> f64 {
    relative_tol * value.abs().max(1e-10)
}

// === TEST CASES ===

#[test]
fn test_loggamma_basic_values() -> GammaResult<()> {
    let test_cases = vec![
        (0.5, 0.5723649429247),
        (1.0, 0.0),
        (2.0, 0.0),
        (3.0, core::f64::consts::LN_2),
        (4.0, 1.791759469228055),
    ];

    println!("\n=== Basic Values Test ===");
    for (x, expected) in test_cases {
        let result = loggamma(create_complex(x, 0.0))?;
        let tolerance = tolerance_for_value(expected, 1e-10);
        
        if approx_equal(&result.re, expected, tolerance) {
            println!("✓ loggamma({}) ≈ {:?}", x, result.re);
        } else {
            println!("✗ loggamma({}) failed check", x);
        }
    }
    Ok(())
}

#[test]
fn test_loggamma_fractional_values() -> GammaResult<()> {
    let test_cases = vec![
        (0.25, 1.2880225246980774),
        (0.75, 0.20328095143129526),
    ];

    println!("\n=== Fractional Values Test ===");
    for (x, expected) in test_cases {
        let result = loggamma(create_complex(x, 0.0))?;
        let tolerance = tolerance_for_value(expected, 1e-10);
        
        if approx_equal(&result.re, expected, tolerance) {
            println!("✓ loggamma({}) ≈ {:?}", x, result.re);
        } else {
            println!("✗ loggamma({}) failed check", x);
        }
    }
    Ok(())
}

#[test]
fn test_loggamma_reference_comparison() -> GammaResult<()> {
    println!("\n=== SciPy Reference Comparison ===");
    // Compare against scipy_reference_values
    Ok(())
}

#[test]
#[ignore]
fn prop_test_loggamma_continuity() {
    println!("Property-based continuity test");
    // Property test implementation
}

#[test]
fn test_loggamma_error_handling() -> GammaResult<()> {
    println!("\n=== Error Handling Test ===");
    // Test error conditions
    Ok(())
}
```

---

## Checklist for New Tests

When adding a new test, verify:

- [ ] Test file follows pattern: `tests/test_<function>.rs`
- [ ] Test function follows pattern: `test_<function>_<scenario>()`
- [ ] Test includes descriptive `println!()` headers
- [ ] Test uses ✓/✗ symbols for pass/fail
- [ ] Error messages are clear and include values
- [ ] Test returns `GammaResult<()>` or `Result<_, _>`
- [ ] Related tests are grouped in same file
- [ ] Helper functions are named descriptively
- [ ] Constants use `UPPER_SNAKE_CASE`
- [ ] Property-based tests use `#[ignore]` if optional

---

## Common Test Naming Mistakes

| Mistake | Reason | Fix |
|---------|--------|-----|
| `test_1()` | No descriptive name | `test_loggamma_basic_values()` |
| `testLoggamma()` | PascalCase in function | `test_loggamma()` |
| `test_loggamma()` | No scenario specified | `test_loggamma_fractional_values()` |
| `loggamma_test()` | Wrong prefix order | `test_loggamma()` |
| `test_my_func()` | Ambiguous abbreviation | `test_loggamma_basic_values()` |
| `test__loggamma()` | Double underscore | `test_loggamma_basic_values()` |

---

## Running Tests by Name

The naming conventions enable easy test discovery and execution:

```bash
# Run all tests
cargo test

# Run all loggamma tests
cargo test test_loggamma

# Run specific test
cargo test test_loggamma_fractional_values

# Run with output
cargo test -- --nocapture

# Run ignored/property tests
cargo test -- --ignored

# Run specific property test
cargo test prop_test_loggamma_continuity -- --ignored --nocapture
```

---

## Related Documentation

- [NAMING_SUMMARY.md](NAMING_SUMMARY.md) - General naming conventions
- [NAMING_DECISION_TREE.txt](NAMING_DECISION_TREE.txt) - Decision-making guide
- [EXAMPLE_TEST_IMPLEMENTATIONS.rs](EXAMPLE_TEST_IMPLEMENTATIONS.rs) - Annotated examples
- [CHEAT_SHEET.txt](CHEAT_SHEET.txt) - Quick reference
