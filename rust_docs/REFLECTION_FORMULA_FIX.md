# Gamma Function Reflection Formula Fix

## Issue
The `gamma640` function had a critical bug in the reflection formula implementation for negative real parts. The code was computing `Γ(1-z)` correctly but then discarding the result and returning `0+0i` instead.

## Root Cause
The original code (lines 32-40 in gamma.rs):
```rust
if z.re < BigFloat::from(0) {
    // Use the reflection formula for negative real parts
    let one_minus_z = BigFloat::from(1u32).sub(...);
    let _ = gamma640(ComplexBigFloat::new(one_minus_z, z.im.clone()))?;
    return Ok(Complex::new(
        HpFloat(BigFloat::from(0u32)),
        HpFloat(BigFloat::from(0u32)),
    ));
}
```

This always returned zero instead of using the actual reflection formula.

## Solution
Implemented the correct Euler reflection formula:
```
Γ(z) = π / (sin(πz) * Γ(1-z))
```

### Changes Made

1. **Added `complex_sin_pi_z()` helper function** (lines 15-48):
   - Computes `sin(πz)` for complex numbers using the formula: `sin(πz) = (e^(iπz) - e^(-iπz)) / (2i)`
   - Properly handles both real and imaginary parts

2. **Corrected reflection formula** (lines 73-105):
   - Computes `Γ(1-z)` via recursive call
   - Computes `sin(πz)` using the helper function
   - Multiplies them together: `sin(πz) * Γ(1-z)`
   - Divides π by the product: `π / (sin(πz) * Γ(1-z))`
   - Returns the computed result instead of zero

3. **Added comprehensive tests** (lines 416-439):
   - `test_gamma256_reflection_formula()`: Tests with gamma(-0.5) = -2√π
   - `test_gamma256_reflection_formula_complex()`: Tests with complex arguments

### Verification
- All 9 tests pass (including 2 new reflection formula tests)
- The code correctly handles:
  - Negative real parts (now uses reflection formula)
  - Complex arguments with negative real parts
  - Edge cases at poles (negative integers)
  - Known values like `gamma(-0.5) = -2√π`

## Mathematical Background
The reflection formula is a fundamental identity for the gamma function that extends its domain to negative values:
```
Γ(z) * Γ(1-z) = π / sin(πz)
```

This allows computation of gamma for negative arguments using gamma of positive arguments.
