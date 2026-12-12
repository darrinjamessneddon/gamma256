# High-precision gamma reference values

From the repository root, install the Julia dependencies once:

```sh
julia --project=scripts/GammaGen -e 'using Pkg; Pkg.instantiate()'
```

Generate the included sample inputs at 256-bit precision:

```sh
julia --project=scripts/GammaGen scripts/GammaGen/src/high_prec_gamma.jl high_prec_gamma.json
```

The output filename and precision in bits are optional positional arguments.
The default filename is `high_prec_gamma.json` in the current directory; for
example, append `512` after the filename for 512-bit values.

The output is a JSON object keyed by the original input strings. Each value has
`re` and `im` fields containing decimal strings, not JSON numbers, so consumers
can parse them directly into arbitrary-precision numbers without an `f64`
conversion. Inputs may be real or Julia-style complex strings, such as
`"3.5 - 2im"`; edit the sample vector or include the script and call
`write_high_prec_gamma_to_json(values, filename, bits)` with a `Vector{String}`.
Inputs and results that are not finite, including gamma poles, are rejected.
Calculations use 32 guard bits and are rounded to the requested precision;
the last digits are not guaranteed to be correctly rounded.

Run the generator tests with:

```sh
julia --project=scripts/GammaGen scripts/GammaGen/test/runtests.jl
```

To compute references for the Rust test generator's input, run from the
repository root:

```sh
julia --project=scripts/GammaGen scripts/GammaGen/verify_tests.jl \
  test-gen/test_data/gamma256_random.json \
  test-gen/test_data/gamma256_random_results.json 1924
```

Input and output paths are relative to the current working directory. When
running from `scripts/GammaGen` instead, use `--project=.` and prefix both
paths with `../../`. Replace example paths with actual files, not placeholders.
