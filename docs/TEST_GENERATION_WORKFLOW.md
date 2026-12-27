# Test Generation Workflow for gamma256

Complete guide to generating, validating, and using high-precision test data for the gamma256 library.

## Overview

The workflow consists of three stages:

1. **Generation** (Rust): Use `test-gen` tool to create random and edge-case test inputs
2. **Computation** (Julia): Load test inputs and compute high-precision reference values
3. **Validation** (Rust): Write tests that compare library outputs against reference values

## Prerequisites

### For Rust Test Generation

- Rust 1.70+ (or the same version used by gamma256)
- `test-gen` binary (included in this repository)

### For Julia Reference Computation

- Julia 1.8+ (1.9+ recommended)
- `JSON.jl` package (included with Julia)
- `BigFloat` support with arbitrary precision

## Stage 1: Generate Test Cases

### Julia Environment Setup

The `test-gen` tool is a Rust binary in the `test-gen/` subdirectory.

```bash
cd test-gen
cargo build --release
```

### Generate Random Test Cases

```bash
# Generate 1000 random test cases for gamma256 (f256-precision)
cargo run --release -- random --function gamma256 --count 1000

# Generate for gamma1024 (BigFloat-precision)
cargo run --release -- random --function gamma1024 --count 1000
```

Output: `test_data/gamma256_random.json`, `test_data/gamma1024_random.json`

### Generate Edge Cases

```bash
# Generate edge cases for a specific function
cargo run --release -- edge-cases --function gamma1024

# Generate for all functions at once
cargo run --release -- all --count 1000
```

Output: `test_data/{function}_edge_cases.json`

### Supported Functions

- `gamma256` - 256-bit (f256) gamma function
- `gamma1024` - 1024-bit (BigFloat) gamma function
- `rgamma256` - Reciprocal gamma (f256)
- `rgamma1024` - Reciprocal gamma (BigFloat)
- `loggamma256` - Log gamma (f256)
- `loggamma1024` - Log gamma (BigFloat)
- `digamma256`, `digamma1024` - Digamma functions
- `trigamma256`, `trigamma1024` - Trigamma functions
- etc.

### JSON Schema

Each generated file contains:

```json
{
  "metadata": {
    "schema_version": "1.0",
    "generated_by": "proptest random generation",
    "timestamp": "2026-12-08T...",
    "function": "gamma1024",
    "test_count": 1000,
    "precision_bits": 3072,
    "notes": "..."
  },
  "tests": [
    {
      "input_real_decimal": "1.5",
      "input_imag_decimal": "2.3",
      "category": "quadrant_1",
      "special": null,
      "notes": "..."
    },
    ...
  ]
}
```

**Key Fields:**

- `input_real_decimal`, `input_imag_decimal` - Complex input as decimal strings
- `input_real_hex`, `input_imag_hex` - Optional: exact bit patterns as hex strings
- `category` - Test classification (real_line, edge, pole, etc.)
- `special` - If present: "NaN", "Infinity", or "NegInfinity"
- `notes` - Human-readable description of this test case

**Precision Guidelines:**

- f256-returning functions → Julia precision should be **1024 bits** (787 guard bits over f256's 237-bit significand)
- 1024-bit BigFloat functions, including the `gamma256` alias → Julia precision should be **3072 bits**

## Stage 2: Compute Reference Values with Julia

### Setup

```bash
# Ensure JSON.jl is available (should be built-in)
julia -e "using JSON; println(\"JSON.jl ready\")"
```

### Run Verification

```bash
# From repository root
cd test-gen

# Compute references for gamma256 random tests (3072-bit Julia precision)
julia ../scripts/GammaGen/verify_tests.jl \
  test_data/gamma256_random.json \
  test_data/gamma256_random_results.json \
  3072

# Compute references for gamma1024 (3072-bit Julia precision)
julia ../scripts/GammaGen/verify_tests.jl \
  test_data/gamma1024_random.json \
  test_data/gamma1024_random_results.json \
  3072
```

The `gamma256` library unit test reads `test-gen/test_data/gamma256_random_results.json`
and runs by default, so keep that file in version control. To run it separately,
use `cargo test --release --lib test_gamma_with_julia_reference`. The complete
1,000-case comparison takes several minutes even with a release build.
The test compares each BigFloat component within one ULP at the configured
`TARGET_PRECISION` of 1024 bits; an expected zero must match exactly. Julia errors,
special values, and insufficient reference precision are reported as errors
rather than skipped. Generate Julia references at 3072 bits to keep oracle
rounding well below the one-ULP threshold.

### Output Format

The Julia script produces results with this schema:

```json
{
  "metadata": {
    "schema_version": "1.0",
    "source_function": "verify_tests.jl",
    "original_test_file": "gamma256_random.json",
    "original_test_count": 1000,
    "result_count": 1000,
    "julia_precision_bits": 3072,
    "gamma_function_name": "gamma256",
    "timestamp": "..."
  },
  "results": [
    {
      "index": 0,
      "input": { ... },
      "output_real_string": "1.234567...",
      "output_imag_string": "2.345678...",
      "is_special": false
    },
    ...
  ]
}
```

**Stored Formats:**

- `output_real_string` / `output_imag_string` - Maximum precision decimal representation
- `is_special` - Flag if result is NaN or Infinity

## Stage 3: Validate in Rust Tests

### Load and Parse Results

Create a test helper module:

```rust
// tests/helpers.rs
use serde::{Deserialize, Serialize};
use std::path::Path;

#[derive(Debug, Deserialize)]
pub struct ReferenceResult {
    pub index: usize,
    pub output_real_string: String,
    pub output_imag_string: String,
    pub is_special: bool,
}

#[derive(Debug, Deserialize)]
pub struct ResultFile {
    pub metadata: serde_json::Value,
    pub results: Vec<ReferenceResult>,
}

pub fn load_reference_results(path: &Path) -> anyhow::Result<ResultFile> {
    let json = std::fs::read_to_string(path)?;
    Ok(serde_json::from_str(&json)?)
}
```

### Write Comparison Tests

```rust
#[test]
fn test_gamma1024_vs_julia_reference() {
    let results = load_reference_results(
        Path::new("test-gen/test_data/gamma1024_random_results.json")
    ).expect("Failed to load reference results");
    
    for ref_result in results.results.iter().take(10) {  // Test first 10
        // Parse high-precision result from Julia
        let expected_real = parse_bigfloat(&ref_result.output_real_string);
        let expected_imag = parse_bigfloat(&ref_result.output_imag_string);
        
        // Parse test input
        let test_input = ...;  // From test case
        
        // Compute with gamma256 library
        let (computed_real, computed_imag) = gamma1024(test_input);
        
        // Verify: allow up to 1 ULP (Unit in Last Place) difference
        assert_ulp_equal(&computed_real, &expected_real, 1.0);
        assert_ulp_equal(&computed_imag, &expected_imag, 1.0);
    }
}

fn assert_ulp_equal(computed: &BigFloat, expected: &BigFloat, max_ulp: f64) {
    // Compute ULP distance
    let abs_diff = (computed - expected).abs();
    let tolerance = expected.abs() * 2.0.powi(expected.exponent() - precision + 1);
    assert!(abs_diff <= tolerance * max_ulp,
        "ULP error too large: computed={}, expected={}, diff={}",
        computed, expected, abs_diff);
}
```

## Workflow Examples

### Complete Flow for gamma256

```bash
# 1. Generate test cases (Rust)
cd test-gen
cargo run --release -- random --function gamma256 --count 500
cargo run --release -- edge-cases --function gamma256

# 2. Validate JSON (Rust)
cargo run --release -- validate --input-file test_data/gamma256_random.json

# 3. Compute references (Julia)
julia ../scripts/GammaGen/verify_tests.jl \
  test_data/gamma256_random.json \
  test_data/gamma256_random_results.json 3072

julia ../scripts/GammaGen/verify_tests.jl \
  test_data/gamma256_edge_cases.json \
  test_data/gamma256_edge_cases_results.json 3072

# 4. Run Rust tests comparing against results
# (Add tests to tests/test_gamma256_validation.rs)
cd ..
cargo test test_gamma256_validation
```

### Complete Flow for All Functions

```bash
cd test-gen

# 1. Generate all test data
cargo run --release -- all --count 1000 --seed 12345

# 2. Validate all files
for file in test_data/*_random.json test_data/*_edge_cases.json; do
  cargo run --release -- validate --input-file "$file"
done

# 3. Compute all references
julia ../scripts/GammaGen/batch_verify.jl  # or use a loop

# 4. Run all validation tests
cd ..
cargo test gamma256_validation
```

## Reproducibility and CI/CD

### Seeding for Determinism

```bash
# Generate with specific seed for reproducible test data
cargo run --release -- random --function gamma256 --count 1000 --seed 42

# Commit seed to version control or document in test metadata
```

### Storing Test Data

Recommendation:

```gitignore
.gitignore additions:
# Large generated test data (commit schema/structure only)
test-gen/test_data/*.json
test-gen/test_data/

# Cache
test-gen/target/
target/
```

Instead, generate test data on-demand in CI or store in a separate test-data repository.

### CI/CD Integration

```yaml
# .github/workflows/test.yml (example)
- name: Generate test data
  run: |
    cd test-gen
    cargo run --release -- all --count 500 --seed ${{ github.run_id }}

- name: Compute Julia references
  run: |
    cd test-gen
    julia ../scripts/GammaGen/verify_tests.jl test_data/*.json results/

- name: Run validation tests
  run: cargo test validation
```

## Troubleshooting

### "Julia can't load test file"

**Symptoms:** `ERROR: SystemError(...): opening file ...`

**Solutions:**

1. Verify file path is correct
2. Check file is valid JSON: `cargo run --release -- validate --input-file <file>`
3. Ensure file exists in working directory

### "BigFloat precision error"

**Symptoms:** Julia results have fewer digits than expected

**Solution:**

```julia
# Explicitly set precision at function scope
setprecision(BigFloat, 3072)  # For gamma1024
z = Complex(BigFloat(x), BigFloat(y))
result = gamma(z)  # Will use 3072-bit precision
```

### "ULP comparison fails"

**Symptoms:** Tests fail with "computed differs from expected by X ULPs"

**Solutions:**

1. Increase ULP tolerance temporarily (1.0 → 2.0) while debugging
2. Use 3072-bit references for BigFloat gamma results; use 1024 bits only for f256 outputs
3. Verify rounding mode consistency (should be to-nearest)
4. Look for numerical instabilities near poles or other special regions

### "Output is NaN/Infinity when it shouldn't be"

**Symptoms:** Tests pass for normal cases but fail for edge cases

**Solutions:**

1. Check if input is near a pole of the function
2. For digamma at negative integers: expect Infinity
3. For gamma of large negative values: may underflow or overflow
4. Consider handling special values explicitly in tests

## Performance Notes

- Generating 1000 random cases: ~100ms
- Edge case generation (per function): ~10ms
- Julia computation (1000 cases): ~30 seconds (depends on machine)
- Validation of JSON: ~50ms per file

## Future Enhancements

Potential improvements to this workflow:

1. **Stratified Sampling** - Ensure coverage of specific regions (poles, zeros, asymptotes)
2. **Automatic Precision Detection** - Determine needed Julia precision from input distribution
3. **Error Analysis** - Compare Rust error values with Julia when both throw errors
4. **Batch Processing** - Parallelize Julia computation over multiple test files
5. **Result Caching** - Cache Julia results to avoid recomputation
6. **Comparison Report** - Generate HTML report of ULP distributions and outliers

## See Also

- [SECOND_TESTING_IMPLEMENTATION_STRATEGY.md](./SECOND_TESTING_IMPLEMENTATION_STRATEGY.md) - Overall testing strategy
- [test-gen/README.md](./test-gen/README.md) - Detailed test-gen CLI reference
- [scripts/GammaGen/verify_tests.jl](./scripts/GammaGen/verify_tests.jl) - Julia verification script
