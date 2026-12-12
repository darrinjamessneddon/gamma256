# Bernoulli Numbers API - Quick Reference

## Import

```rust
use gamma256::coefficients::{
    BernoulliNumber,
    calculate_bernoulli_numbers,
    get_bernoulli_number,
};
```

## Quick Start

### Calculate multiple Bernoulli numbers
```rust
let bernoullis = calculate_bernoulli_numbers(10)?;
// bernoullis[0].value = B_0 = 1
// bernoullis[1].value = B_1 = -1/2
// bernoullis[2].value = B_2 = 1/6
// ...
```

### Get a single Bernoulli number
```rust
let b2 = get_bernoulli_number(2)?;  // 1/6
let b3 = get_bernoulli_number(3)?;  // 0 (odd > 1)
```

### Work with the value
```rust
let b = &bernoullis[2];
let rational = b.as_rational();  // &BigRational
let numer = rational.numer();    // &BigInt
let denom = rational.denom();    // &BigInt
```

## Common Patterns

### For Euler-Maclaurin formula
```rust
let n_terms = 20;  // Number of Bernoulli numbers needed
let bernoullis = calculate_bernoulli_numbers(n_terms)?;

for (k, b_2k) in bernoullis.iter().enumerate().step_by(2) {
    if k > 0 {  // Skip B_0, start with B_2
        // Use b_2k.value in Euler-Maclaurin expansion
        let coeff = &b_2k.value / (factorial(k) as i32);
    }
}
```

### For polygamma functions
```rust
// Compute digamma using Euler-Maclaurin
let bernoullis = calculate_bernoulli_numbers(15)?;
let z = BigFloat::from(5);
let mut digamma_approx = z.ln(...);  // log(z) term

// Add Bernoulli correction terms
for k in 1..bernoullis.len() {
    if k % 2 == 0 {  // Even indices
        let term = &bernoullis[k].value / &(2 * k) as i32;
        // Add to digamma_approx
    }
}
```

## API Summary

| Function | Returns | Purpose |
|----------|---------|---------|
| `calculate_bernoulli_numbers(n)` | `GammaResult<Vec<BernoulliNumber>>` | Get first n Bernoulli numbers |
| `get_bernoulli_number(n)` | `GammaResult<BigRational>` | Get single B_n |
| `BernoulliNumber::new(idx, val)` | `BernoulliNumber` | Create struct manually |
| `b.as_rational()` | `&BigRational` | Extract rational value |

## Properties

- **B_0** = 1
- **B_1** = -1/2
- **B_n** = 0 for all odd n > 1
- **B_n** ≠ 0 for even n > 0
- Denominators grow rapidly (B_2 → 6, B_4 → 30, B_6 → 42, ...)

## Performance Tips

1. Pre-compute once: `calculate_bernoulli_numbers(50)` once at startup
2. Cache the result globally or in a lazy_static
3. Reuse for all polygamma function computations
4. Use `step_by(2)` to iterate only even-indexed (non-zero) Bernoulli numbers

## Error Handling

```rust
match calculate_bernoulli_numbers(20) {
    Ok(bernoullis) => {
        // Use bernoullis
    }
    Err(e) => {
        eprintln!("Failed to compute Bernoulli numbers: {:?}", e);
    }
}
```

## Example: Complete Digamma Computation

```rust
use gamma256::coefficients::calculate_bernoulli_numbers;
use astro_float::BigFloat;

fn digamma_approximate(z: f64, precision: usize) -> Result<BigFloat, String> {
    // Get Bernoulli numbers
    let bernoullis = calculate_bernoulli_numbers(15)
        .map_err(|e| format!("Bernoulli error: {:?}", e))?;
    
    let z_bf = BigFloat::from(z);
    
    // Main asymptotic term: log(z)
    let mut result = z_bf.ln(...);
    
    // Correction term: -1/(2z)
    result = result - BigFloat::from(0.5) / &z_bf;
    
    // Bernoulli series: sum_{k=1}^{n} B_{2k} / (2k * z^{2k})
    for k in 1..bernoullis.len() / 2 {
        if 2 * k < bernoullis.len() {
            let b_2k = &bernoullis[2 * k].value;
            // ... add terms to result
        }
    }
    
    Ok(result)
}
```

## See Also

- [BERNOULLI_API.md](BERNOULLI_API.md) — Complete API documentation
- [src/coefficients/bernoulli.rs](/src/coefficients/bernoulli.rs) — Implementation
- [tests/test_bernoulli.rs](/tests/test_bernoulli.rs) — Test examples
