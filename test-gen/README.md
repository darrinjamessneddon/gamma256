# Test Data Generator for gamma256

A high-precision test data generation tool for the `gamma256` Rust library. Generates JSON test cases that can be validated against Julia reference implementations.

## Purpose

The `gamma256` library requires high-precision reference values to validate outputs. This tool generates:

1. **Random test cases** - Generated using `proptest` with controllable randomness
2. **Edge cases** - Hand-crafted boundary conditions, poles, special values
3. **Precision-matched data** - Each test includes metadata about required Julia precision

## Schema Version

Current schema: **1.0**

## Test Data Structure

Each test data file (`*.json`) contains:

```json
{
  "metadata": {
    "schema_version": "1.0",
    "generated_by": "proptest random generation",
    "timestamp": "2024-12-08T...",
    "function": "gamma1024",
    "test_count": 1000,
    "precision_bits": 3072,
    "notes": "..."
  },
  "tests": [
    {
      "input_real_decimal": "1.5",
      "input_imag_decimal": "2.3",
      "input_real_hex": "0x...",  // optional
      "input_imag_hex": "0x...",  // optional
      "category": "quadrant_1",    // optional
      "special": "NaN",            // optional: NaN, Infinity, NegInfinity
      "notes": "..."               // optional
    }
  ]
}
```

## Installation

From the gamma256 project root:

```bash
cd test-gen
cargo build --release
```

## Usage

### Generate Random Test Cases

```bash
# Generate 1000 random test cases for gamma256
cargo run --release -- random --function gamma256 --count 1000

# Generate with a specific seed (for reproducibility)
cargo run --release -- random --function gamma1024 --count 500 --seed 42

# Generate to custom output directory
cargo run --release -- --output-dir /path/to/tests random --function loggamma256 --count 2000
```

### Generate Edge Cases

```bash
# Generate edge case tests for a specific function
cargo run --release -- edge-cases --function gamma1024

# Multiple functions
for func in gamma256 gamma1024 rgamma256 rgamma1024 loggamma256 loggamma1024; do
  cargo run --release -- edge-cases --function $func
done
```

### Generate All Test Data

```bash
# Generate both random and edge cases for all functions
cargo run --release -- all --count 1000 --seed 12345

# This generates 2 files per function:
# - {function}_random.json (1000 random cases)
# - {function}_edge_cases.json (40+ edge cases)
```

### Validate Test Files

```bash
# Check that a generated test file is valid
cargo run --release -- validate --input-file test_data/gamma256_random.json
```

## Precision Guidelines

The tool automatically sets Julia precision based on function name:

| Function Type | Julia Precision | Reason |
| --- | --- | --- |
| `*256` functions | 1024 bits | 787 guard bits over f256's 237-bit significand |
| `*1024` functions | 3072 bits | 1024+ guard bits over 2048-bit BigFloat, ensures 0.5-1 ULP accuracy |

## Workflow with Julia

### Step 1: Generate Test Cases (Rust)

```bash
cargo run --release -- all --count 1000
```

Output files:

- `test_data/gamma256_random.json`
- `test_data/gamma256_edge_cases.json`
- `test_data/gamma1024_random.json`
- `test_data/gamma1024_edge_cases.json`
- ... (and more for other functions)

### Step 2: Compute Reference Values (Julia)

From the `test-gen` directory:

```bash
julia --project=../scripts/GammaGen ../scripts/GammaGen/verify_tests.jl \
  test_data/gamma256_random.json test_data/gamma256_random_results.json 1024
```

### Step 3: Validate in Rust Tests

Add tests that load the Julia-computed results and compare:

```rust
#[test]
fn test_gamma256_against_julia_reference() {
    let results = load_reference_results("test_data/gamma256_random_results.json");
    for (test_case, expected) in results {
        let computed = gamma256(test_case.input);
        assert_ulp_equal(computed, expected, 1.0);  // 1 ULP tolerance
    }
}
```

## Edge Cases Included

The tool generates edge cases covering:

- **Real line**: 0, ±0.5, ±1, ±2 (poles for some functions)
- **Small values**: 1e-10, 1e-100, 1e-300 (near subnormal)
- **Large values**: 1e10, 1e100, near f64 max
- **Imaginary axis**: Pure imaginary values ±1, ±10, ±100
- **Complex plane quadrants**: All four quadrants
- **Near poles**: Values just before/after negative integer poles
- **Large magnitude**: Example: (100, 19999.9i) that underflows in f64
- **Special values**: NaN, ±Infinity

## Special Float Handling

The tool generates test cases for special float values:

- `NaN` - Not a number
- `Infinity` - Positive infinity
- `-Infinity` - Negative infinity

These are marked with the `special` field in the JSON. Julia validation should:

1. Accept special inputs without panicking
2. For poles (e.g., digamma at negative integers): expect Infinity with correct sign
3. For invalid inputs (NaN): expect NaN in output or error handling

## Reproducibility

Use the `--seed` parameter to generate reproducible random test cases:

```bash
# Always generates the same 1000 cases
cargo run --release -- random --function gamma256 --count 1000 --seed 12345
```

This is useful for:

- CI/CD pipelines (consistent test data)
- Debugging failures (reproduce exact test case)
- Collaboration (share seed to get identical cases)

## Output Directory Structure

```text
test_data/
├── gamma256_random.json
├── gamma256_edge_cases.json
├── gamma1024_random.json
├── gamma1024_edge_cases.json
├── rgamma256_random.json
├── rgamma256_edge_cases.json
├── rgamma1024_random.json
├── rgamma1024_edge_cases.json
├── loggamma256_random.json
├── loggamma256_edge_cases.json
├── loggamma1024_random.json
├── loggamma1024_edge_cases.json
├── ...
```

## Performance Notes

Generating test data is fast:

- 1000 random test cases: ~100ms
- Edge cases per function: ~10ms
- Validation: ~50ms per file

The expensive step is Julia computation on reference values.

## Future Enhancements

Potential improvements:

1. **Custom strategies**: Allow user-defined proptest strategies for specific functions
2. **Stratified sampling**: Ensure coverage of specific regions (poles, zeros, etc.)
3. **Bit pattern analysis**: Generate test cases with specific bit patterns
4. **Comparison output**: Directly output format compatible with Rust comparison tests
5. **Statistical validation**: Analyze distribution of generated test cases

## Troubleshooting

### "Invalid test cases" in validation

Check that:

- All `input_real_decimal` and `input_imag_decimal` are valid f64 strings
- Hex strings (if present) are valid hexadecimal with 0x prefix
- JSON is well-formed

### Large file sizes

- Random generation: 1000 test cases ≈ 50-100 KB
- Edge cases: ~10-20 KB per function
- Use `--count` to adjust random case volume

### Julia can't load test file

Ensure:

- Test file is valid JSON (use `validate` subcommand)
- Julia has `JSON.jl` installed
- File path is correct
- Precision bits match Julia `setprecision` block

## Contributing

When adding new functions or test strategies:

1. Update `get_precision_for_function()` in `generators.rs`
2. Add edge cases in `generate_edge_cases()`
3. Update this README with new function names
4. Run validation to ensure schema compliance
