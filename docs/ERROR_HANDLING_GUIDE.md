# Error Handling Guide for gamma256

## Overview

The `gamma256` library now uses a unified error handling system that combines `ParseError` and `MathError` into a single `Error` enum. This makes it easy to handle both types of errors simultaneously using Rust's `?` operator.

## Core Types

### Error Enum
```rust
pub enum Error {
    Parse(ParseError),
    Math(MathError),
}
```

### Result Type Alias
```rust
pub type GammaResult<T> = Result<T, Error>;
```

## Available Error Variants

### ParseError
- `InvalidFormat` - When input format is invalid
- `UnexpectedCharacter` - When an unexpected character is encountered

### MathError
- `ParameterOutOfRange` - When a parameter is outside valid range
- `Pole` - When computation hits a pole
- `DivisionByZero` - Division by zero encountered
- `Overflow` - Numerical overflow
- `Underflow` - Numerical underflow

## Usage Examples

### Basic Function with Combined Error Handling

```rust
use crate::error::{Error, GammaResult, MathError, ParseError};

fn parse_and_compute(input: &str, param: f64) -> GammaResult<f256> {
    // Parse input - automatically converts ParseError to Error
    let value = parse_input(input)?;
    
    // Perform computation - automatically converts MathError to Error
    let result = compute_gamma(value, param)?;
    
    Ok(result)
}

fn parse_input(input: &str) -> GammaResult<f256> {
    if input.is_empty() {
        return Err(Error::Parse(ParseError::InvalidFormat));
    }
    // ... parsing logic
    Ok(f256::from(0.0))
}

fn compute_gamma(value: f256, param: f64) -> GammaResult<f256> {
    if param < 0.0 {
        return Err(Error::Math(MathError::ParameterOutOfRange));
    }
    // ... computation logic
    Ok(value)
}
```

### Pattern Matching on Errors

```rust
match parse_and_compute("42.5", 2.0) {
    Ok(result) => println!("Result: {}", result),
    Err(Error::Parse(e)) => eprintln!("Parse error: {}", e),
    Err(Error::Math(e)) => eprintln!("Math error: {}", e),
}
```

### Chaining Operations

```rust
fn complex_workflow(input: &str) -> GammaResult<f256> {
    let x = parse_input(input)?;              // May return ParseError
    let y = validate_range(x)?;              // May return MathError
    let result = compute_function(y)?;       // May return MathError
    Ok(result)
}
```

### Converting Individual Errors

```rust
// Automatic conversion via From trait
fn returns_parse_error() -> Result<(), ParseError> {
    Err(ParseError::InvalidFormat)
}

fn converts_to_combined_error() -> GammaResult<()> {
    returns_parse_error()
        .map_err(|e| Error::from(e))?;
    Ok(())
}

// Or with the ? operator (automatic):
fn even_simpler() -> GammaResult<()> {
    let _x = returns_parse_error()?;  // Automatically converts
    Ok(())
}
```

### Display and Logging

```rust
match parse_and_compute("bad input", 2.0) {
    Ok(result) => println!("Result: {}", result),
    Err(e) => {
        // Error implements Display
        eprintln!("Error occurred: {}", e);
    }
}
```

## Migration Guide

### Old Style (Before)
```rust
pub fn old_function() -> Result<f256, ParseError> {
    // only handled ParseError
    Ok(f256::from(0.0))
}
```

### New Style (After)
```rust
pub fn new_function() -> GammaResult<f256> {
    // handles both ParseError and MathError
    Ok(f256::from(0.0))
}
```

## Exporting from Your Modules

To use the error types in your module:

```rust
// At the top of your module
use crate::error::{Error, GammaResult, MathError, ParseError};

// Or import from the main module
use gamma256::error::{Error, GammaResult, MathError, ParseError};
```

## Key Advantages

1. **Unified Error Handling** - Single `Result` type for both error classes
2. **Automatic Conversion** - `From` traits handle automatic error conversion with `?`
3. **Clear Display Messages** - Error variants have descriptive display implementations
4. **Type Safety** - Compile-time checking ensures errors are properly handled
5. **Consistency** - All functions in the library use the same error type

## Compile Check

The library has been verified to compile successfully with the new error handling system:
```
✓ cargo check passes
✓ All type conversions work correctly
✓ Error module is properly exported
```
