# Naming Conventions Summary

## Overview

This document provides a quick reference for all naming conventions used in gamma256. For detailed decision-making guidance, see [NAMING_DECISION_TREE.txt](NAMING_DECISION_TREE.txt).

---

## Module and File Naming

| Category | Pattern | Example | Location |
|----------|---------|---------|----------|
| **Module** (directory) | `snake_case` | `gamma`, `coefficients`, `primitives` | `src/` |
| **File** (implementation) | `snake_case.rs` | `gamma.rs`, `coefficients.rs`, `primitives.rs` | `src/module/` |
| **mod.rs** | `mod.rs` | Always `mod.rs` | `src/module/` |
| **Internal module** | `snake_case/` with `mod.rs` | `gamma/mod.rs`, `error/error/mod.rs` | `src/module/` |

---

## Function Naming

| Category | Pattern | Example | Rule |
|----------|---------|---------|------|
| **Public function** | `snake_case` | `loggamma()`, `rgamma256()`, `digamma()` | Always snake_case |
| **Private helper** | `snake_case` | `complex_ln()`, `kahan_sum()` | Underscore prefix not needed |
| **Generic function** | Base name + precision | `gamma()`, `gamma256()`, `gamma1024()` | Suffix with precision variant |
| **Test function** | `test_<what>()` | `test_loggamma_basic_values()` | Prefix with `test_` |

### Precision Variants
Functions are suffixed with their bit precision:
- **`gamma256`** - 256-bit precision variant
- **`gamma1024`** - 1024-bit precision variant
- **`rgamma256`** - Reciprocal gamma, 256-bit
- **`loggamma256`** - Log-gamma, 256-bit

---

## Struct and Type Naming

| Category | Pattern | Example | Location |
|----------|---------|---------|----------|
| **Public struct** | `PascalCase` | `ComplexBigFloat`, `Error`, `Kahan` | Visible in API |
| **Wrapper type** | `PascalCase` | `HpFloat`, `Complex256f` | Type aliases and newtype |
| **Result type** | `<Name>Result<T>` | `GammaResult<T>` | Error module |
| **Enum** | `PascalCase` | `Error`, `MathError`, `RoundingMode` | Public enums |
| **Enum variant** | `PascalCase` | `Error::Math()`, `Error::Precision()` | Variant constructors |

---

## Constant and Configuration Naming

| Category | Pattern | Example | Rule |
|----------|---------|---------|------|
| **Global constant** | `UPPER_SNAKE_CASE` | `WORKING_PRECISION`, `SPOUGE_A` | All capitals |
| **Magic number constant** | `UPPER_SNAKE_CASE` | `ROUNDING_MODE`, `MAX_ITERATIONS` | Defined in `config.rs` |
| **Coefficient array** | `snake_case` | `spouge_coefficients`, `bernoulli_numbers` | Lowercase for data arrays |

---

## Test File and Function Naming

### File Naming
```
tests/
├── test_<function>.rs           # Test for specific function
│   ├── test_loggamma.rs
│   ├── test_bernoulli.rs
│   └── test_digamma_reflection.rs
│
└── helpers_<purpose>.rs         # Helper utilities
    └── helpers_reference.rs      # Reference implementations
```

### Test Function Naming
```rust
#[test]
fn test_<function>_<scenario>() {
    // Pattern: test_<what>_<condition>
}

// Examples:
test_loggamma_basic_values()
test_loggamma_fractional_values()
test_loggamma_larger_values()
test_rgamma_adaptive_precision_at_poles()
test_digamma_reflection_symmetry()
test_bernoulli_computation_accuracy()
```

**Convention**:
- Prefix: `test_`
- Main subject: `<function_name>`
- Scenario: `<what_is_being_tested>`
- Use underscores to separate words

---

## Variable Naming in Implementation

| Category | Pattern | Example | Context |
|----------|---------|---------|---------|
| **Loop counter** | Single letter or descriptive | `i`, `n`, `idx` | Commonly `i`, `j`, `k` for indices |
| **Accumulator** | Descriptive verb+noun | `sum_part`, `product_term` | Variables being accumulated |
| **Temporary value** | Descriptive | `ln_mag`, `cos_im`, `exp_re` | Short-lived intermediate |
| **Boolean flag** | `is_<condition>` | `is_negative`, `is_converged` | Predicates as prefix |
| **Result variable** | `result` or specific | `result`, `value`, `output` | Return value placeholder |

---

## Import and Module Aliasing

| Pattern | Example | Usage |
|---------|---------|-------|
| **Full path** | `use gamma256::gamma::gamma::loggamma;` | Public API |
| **Glob import** (careful) | `use crate::primitives::*;` | Internal modules only |
| **Aliased import** | `use crate::config::WORKING_PRECISION as PREC;` | Avoid collision |
| **Self imports** | `use crate::*;` | Within same crate |

---

## Documentation Comment Conventions

### Function Documentation
```rust
/// Compute complex logarithm: ln(z) = ln(|z|) + i*arg(z)
/// Using the principal branch where -π < arg(z) ≤ π
fn complex_ln(z: &Complex<BigFloat>, consts: &mut astro_float::Consts) -> GammaResult<Complex<BigFloat>> {
    // ...
}
```

**Rules**:
- Use `///` for public functions
- First line: brief description
- Include mathematical notation in backticks
- Explain special cases (branches, domains, error conditions)
- Use `///` for multi-line docs

### Internal Comments
```rust
// Magnitude squared: |z|^2 = re^2 + im^2
let mag_sq = ...;

// Compute atan2(im, re) using atan and explicit quadrant correction.
let ln_im = ...;
```

**Rules**:
- Use `//` for inline explanations
- Comment the "why", not the "what" (code shows the what)
- Explain non-obvious algorithm steps

---

## Error Message Conventions

```rust
Error::Math(MathError::new("Input magnitude exceeds the gamma1024 limit"))
Error::Precision(PrecisionError::new("Convergence failed after 10000 iterations"))
Error::Domain(DomainError::new("Gamma pole detected at z = -1"))
```

**Rules**:
- Clear, descriptive message (10-50 words)
- Capitalize first letter
- Include relevant values or thresholds
- End with period if complete sentence

---

## Examples by Context

### Complete Function Example
```rust
/// Compute complex exponential: e^(a + bi) = e^a * (cos(b) + i*sin(b))
pub fn complex_exp(z: &Complex<BigFloat>, consts: &mut astro_float::Consts) -> GammaResult<Complex<BigFloat>> {
    // e^a part
    let exp_re = z.re.exp(WORKING_PRECISION, RoundingMode::ToEven, consts);
    
    // cos(b) and sin(b)
    let cos_im = z.im.cos(WORKING_PRECISION, RoundingMode::ToEven, consts);
    let sin_im = z.im.sin(WORKING_PRECISION, RoundingMode::ToEven, consts);
    
    // Multiply e^a by (cos(b) + i*sin(b))
    let re = exp_re.mul(&cos_im, WORKING_PRECISION, RoundingMode::ToEven);
    let im = exp_re.mul(&sin_im, WORKING_PRECISION, RoundingMode::ToEven);
    
    Ok(Complex::new(re, im))
}
```

### Complete Test Example
```rust
#[test]
fn test_loggamma_fractional_values() -> GammaResult<()> {
    let test_cases: Vec<(f64, f64)> = vec![
        (0.25, 1.2880225246980774),
        (0.75, 0.20328095143129526),
    ];

    println!("\n=== Fractional Values Test ===");
    for (x, expected) in test_cases {
        let result = loggamma(create_complex(x, 0.0))?;
        let tolerance = 1e-10_f64 * expected.abs().max(1e-10);
        
        if approx_equal(&result.re, expected, tolerance) {
            println!("✓ loggamma({}) ≈ {:?} (expected {})", x, result.re, expected);
        }
    }
    
    Ok(())
}
```

---

## Decision Tree Quick Reference

For detailed guidance on naming decisions, see [NAMING_DECISION_TREE.txt](NAMING_DECISION_TREE.txt).

**Quick lookup by question**:
- "Should my function be `compute_X` or `X`?" → See decision tree Q1
- "How do I name precision variants?" → See decision tree Q2
- "What goes in test names?" → See decision tree Q3
- "How should I name temporary variables?" → See decision tree Q4
- "When do I use inline comments?" → See decision tree Q5

---

## Related Documentation

- [NAMING_DECISION_TREE.txt](NAMING_DECISION_TREE.txt) - Detailed decision-making guide
- [TEST_NAMING_CONVENTION_GUIDE.md](TEST_NAMING_CONVENTION_GUIDE.md) - Test-specific conventions
- [EXAMPLE_TEST_IMPLEMENTATIONS.rs](EXAMPLE_TEST_IMPLEMENTATIONS.rs) - Annotated examples
- [FILES_GUIDE.txt](FILES_GUIDE.txt) - File organization and structure
- [CHEAT_SHEET.txt](CHEAT_SHEET.txt) - Quick reference snippets
