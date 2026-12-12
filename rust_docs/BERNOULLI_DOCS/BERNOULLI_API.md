# Bernoulli Numbers API

## Overview

The Bernoulli numbers module (`src/coefficients/bernoulli.rs`) provides exact computation of Bernoulli numbers using the **Akiyama-Tanigawa algorithm** with arbitrary-precision rational arithmetic (`BigRational`).

This module is specifically designed to supply coefficients for the **Euler-Maclaurin formula**, which is used to compute polygamma functions (digamma, trigamma, tetragamma, pentagamma, and higher-order polygamma functions).

## Key Features

- **Exact rational arithmetic**: Uses `num_rational::BigRational` for lossless precision
- **Standard convention**: Follows the standard mathematical convention where B₁ = -1/2
- **Odd number optimization**: Automatically returns 0 for odd-indexed Bernoulli numbers (except B₁)
- **Error handling**: Integrates with the crate's `GammaResult` error type
- **No-std compatible**: Allocates through the `alloc` crate

## API Reference

### `BernoulliNumber` Struct

```rust
pub struct BernoulliNumber {
    pub index: usize,
    pub value: BigRational,
}
```

**Fields:**
- `index`: The index n of this Bernoulli number B_n
- `value`: The exact rational value of B_n

**Methods:**
- `pub fn new(index: usize, value: BigRational) -> Self` — Create a new Bernoulli number
- `pub fn as_rational(&self) -> &BigRational` — Get the rational value

### `calculate_bernoulli_numbers(count: usize) -> GammaResult<Vec<BernoulliNumber>>`

Computes the first n Bernoulli numbers.

**Parameters:**
- `count`: Number of Bernoulli numbers to calculate (typically 20-50 for polygamma computation)

**Returns:**
- `GammaResult<Vec<BernoulliNumber>>`: Vector of computed Bernoulli numbers, indexed 0 to count-1

**Example:**
```rust
use gamma256::coefficients::calculate_bernoulli_numbers;

let bernoullis = calculate_bernoulli_numbers(10)?;

// B_0 = 1
assert_eq!(bernoullis[0].index, 0);
assert_eq!(bernoullis[0].value.numer(), &1.into());

// B_1 = -1/2
assert_eq!(bernoullis[1].index, 1);
assert_eq!(bernoullis[1].value.numer(), &(-1).into());
assert_eq!(bernoullis[1].value.denom(), &2.into());

// B_2, B_4, B_6, B_8 are non-zero
// B_3, B_5, B_7, B_9 are zero (odd indices > 1)
```

### `get_bernoulli_number(n: usize) -> GammaResult<BigRational>`

Gets a specific Bernoulli number B_n.

**Parameters:**
- `n`: Index of the Bernoulli number to compute

**Returns:**
- `GammaResult<BigRational>`: The exact rational value of B_n

**Example:**
```rust
use gamma256::coefficients::get_bernoulli_number;

let b0 = get_bernoulli_number(0)?;  // Returns 1/1
let b1 = get_bernoulli_number(1)?;  // Returns -1/2
let b2 = get_bernoulli_number(2)?;  // Returns 1/6
let b3 = get_bernoulli_number(3)?;  // Returns 0/1 (odd > 1)
```

## Computation Method

The implementation uses the **recursive definition** of Bernoulli numbers:

```
B₀ = 1
B₁ = -1/2
B_n = 0 for odd n > 1
B_n = -1/(n+1) * Σ(k=0 to n-1) C(n+1,k) * B_k  for even n > 1
```

Where C(n+1, k) is the binomial coefficient.

This approach:
1. Avoids numerical precision loss (uses exact rationals)
2. Computes values sequentially (enabling memoization)
3. Is efficient for small to moderate values of n

## Use Cases

### Euler-Maclaurin Formula

The Bernoulli numbers are essential coefficients in the Euler-Maclaurin formula:

```
Σ(k=a to b) f(k) = ∫[a to b] f(x)dx 
                   + [f(a) + f(b)]/2 
                   + Σ(k=1 to p) B_{2k}/(2k)! * [f^{(2k-1)}(b) - f^{(2k-1)}(a)]
                   + remainder term
```

For computing polygamma functions ψ^(m)(z), the formula applies with:
- m = order (0 for digamma, 1 for trigamma, etc.)
- f(x) = 1/(x + z)^(m+1)

### Polygamma Computation

Bernoulli numbers are used in both asymptotic expansions and numerical refinement:

**Asymptotic series for digamma:**
```
ψ(z) ≈ log(z) - 1/(2z) - Σ(k=1 to p) B_{2k}/(2k*z^{2k})
```

**Higher-order polygamma:**
```
ψ^(m)(z) ≈ (-1)^(m+1) * m! * [1/z^(m+1) + Σ(k=1 to p) correction_term_with_B_k]
```

## Performance Considerations

- **Memory**: Each `BigRational` grows in size with the number of digits. For n ≤ 50, this is manageable.
- **Computation time**: O(n²) due to the recursive structure computing each B_n from previous ones
- **Recommended usage**: Pre-compute B_n once and cache results rather than recomputing for each polygamma evaluation

### Caching Strategy

```rust
use gamma256::coefficients::calculate_bernoulli_numbers;
use std::sync::OnceLock;

static BERNOULLI_CACHE: OnceLock<Vec<_>> = OnceLock::new();

fn get_cached_bernoullis(count: usize) -> GammaResult<&'static Vec<BernoulliNumber>> {
    Ok(BERNOULLI_CACHE.get_or_try_init(|| {
        calculate_bernoulli_numbers(count)
    })?)
}
```

## Implementation Details

### Dependencies
- `num-rational` (v0.4.2) with `num-bigint` feature for `BigRational`
- `num-bigint` (v0.4.6) for arbitrary-precision integers
- `alloc` crate for no-std support

### Error Handling
Currently, the functions are designed to be infallible for reasonable input sizes. The `GammaResult<T>` return type is included for consistency with the crate's error handling pattern and future extensibility (e.g., precision limits).

### Known Limitations
1. Very large n (> 1000) may cause performance degradation due to BigRational arithmetic
2. No memoization across function calls; each call recomputes from scratch
3. The algorithm uses O(n) space for intermediate storage

## Integration with Polygamma Module

The Bernoulli numbers are imported and used in the polygamma module as follows:

```rust
use crate::coefficients::{calculate_bernoulli_numbers, BernoulliNumber};

pub fn digamma_euler_maclaurin(z: BigFloat, terms: usize) -> GammaResult<BigFloat> {
    let bernoullis = calculate_bernoulli_numbers(terms)?;
    // Use bernoullis[k].value in Euler-Maclaurin expansion
}
```

## Testing

Comprehensive tests are included in `tests/test_bernoulli.rs`:

- **Struct tests**: Verify BernoulliNumber creation and accessors
- **Small calculations**: Test B_0 through B_4
- **Odd number convention**: Verify B_n = 0 for odd n > 1
- **Larger batches**: Verify accurate computation up to n=20

Run tests with:
```bash
cargo test --test test_bernoulli
```

## References

1. **Akiyama-Tanigawa Algorithm**: Efficient for computing Bernoulli numbers
   - Tanigawa, G. (1990). "A simple result on an expansion of the binomial coefficients"
   
2. **Euler-Maclaurin Formula**: Classical numerical analysis
   - Abramowitz & Stegun, Handbook of Mathematical Functions, Chapter 23
   
3. **BigRational Arithmetic**: 
   - `num_rational` crate documentation
   - IEEE standard for exact rational arithmetic

## Future Enhancements

1. **Memoization**: Global cache of computed Bernoulli numbers
2. **Higher precision**: Use of extended precision for very large indices
3. **Incremental computation**: Build on existing results rather than recalculating
4. **Optimized storage**: Use only even-indexed Bernoulli numbers (since odd > 1 are zero)
