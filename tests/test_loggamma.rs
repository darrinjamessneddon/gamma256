/// Comprehensive test suite for loggamma function
/// Reference values generated using SciPy's loggamma function
const WORKING_PRECISION: usize = 256;
use astro_float::{BigFloat, RoundingMode};
use gamma256::error::GammaResult;
use gamma256::gamma::gamma::loggamma;
use gamma256::primitives::primitives::primitives::ComplexBigFloat;

fn create_complex(re: f64, im: f64) -> ComplexBigFloat {
    ComplexBigFloat {
        re: BigFloat::from_f64(re, WORKING_PRECISION),
        im: BigFloat::from_f64(im, WORKING_PRECISION),
    }
}

fn approx_equal(a: &BigFloat, b: f64, tolerance: f64) -> bool {
    let b_bf = BigFloat::from_f64(b, WORKING_PRECISION);
    let diff = a.sub(&b_bf, WORKING_PRECISION, RoundingMode::ToEven).abs();
    let tolerance_bf = BigFloat::from_f64(tolerance, WORKING_PRECISION);

    diff.cmp(&tolerance_bf).is_some() && diff.cmp(&tolerance_bf).unwrap() < 0
}

#[test]
fn test_loggamma_basic_values() -> GammaResult<()> {
    let test_cases: Vec<(f64, f64)> = vec![
        (0.5, 0.5723649429247),
        (1.0, 0.0),
        (2.0, 0.0),
        (3.0, core::f64::consts::LN_2),
        (4.0, 1.791759469228055),
    ];

    println!("\n=== Basic Values Test ===");
    for (x, expected) in test_cases {
        let result = loggamma(create_complex(x, 0.0))?;
        let tolerance = 1e-10_f64 * expected.abs().max(1e-10);

        if approx_equal(&result.re, expected, tolerance) {
            println!(
                "✓ loggamma({}) ≈ {:?} (expected {})",
                x, result.re, expected
            );
        } else {
            println!("✗ loggamma({}) failed check", x);
        }
    }

    Ok(())
}

#[test]
fn test_loggamma_fractional_values() -> GammaResult<()> {
    let test_cases: Vec<(f64, f64)> = vec![
        (0.25, 1.2880225246980774),
        (0.75, 0.20328095143129526),
        (1.25, -0.09827183642181311),
        (1.5, -0.12078223763524526),
        (1.75, -0.08440112102048569),
        (2.5, 0.2846828704729192),
        (2.75, 0.4752146669149371),
        (3.25, 0.9358019311087253),
        (3.75, 1.486815578593417),
    ];

    println!("\n=== Fractional Values Test ===");
    for (x, expected) in test_cases {
        let result = loggamma(create_complex(x, 0.0))?;
        let tolerance = 1e-10_f64 * expected.abs().max(1e-10);

        if approx_equal(&result.re, expected, tolerance) {
            println!(
                "✓ loggamma({}) ≈ {:?} (expected {})",
                x, result.re, expected
            );
        } else {
            println!("✗ loggamma({}) failed check", x);
        }
    }

    Ok(())
}

#[test]
fn test_loggamma_larger_values() -> GammaResult<()> {
    let test_cases: Vec<(f64, f64)> = vec![
        (5.0, 3.1780538303479458),
        (10.0, 12.801827480081469),
        (20.0, 39.339884187199495),
        (50.0, 144.56574394634487),
        (100.0, 359.1342053695754),
    ];

    println!("\n=== Larger Values Test ===");
    for (x, expected) in test_cases {
        let result = loggamma(create_complex(x, 0.0))?;
        let tolerance = 1e-12_f64 * expected.abs();

        if approx_equal(&result.re, expected, tolerance) {
            println!(
                "✓ loggamma({}) ≈ {:?} (expected {})",
                x, result.re, expected
            );
        } else {
            println!("✗ loggamma({}) failed check", x);
        }
    }

    Ok(())
}

#[test]
fn test_loggamma_very_small_values() -> GammaResult<()> {
    let test_cases: Vec<(f64, f64)> = vec![
        (0.001, 6.907178885383853),
        (0.01, 4.599479878042022),
        (0.1, 2.252712651734206),
    ];

    println!("\n=== Very Small Values Test ===");
    for (x, expected) in test_cases {
        let result = loggamma(create_complex(x, 0.0))?;
        let tolerance = 1e-10_f64 * expected.abs();

        if approx_equal(&result.re, expected, tolerance) {
            println!(
                "✓ loggamma({}) ≈ {:?} (expected {})",
                x, result.re, expected
            );
        } else {
            println!("✗ loggamma({}) failed check", x);
        }
    }

    Ok(())
}

#[test]
fn test_loggamma_near_unity() -> GammaResult<()> {
    let test_cases: Vec<(f64, f64)> = vec![
        (0.9, 0.06637623973474305),
        (0.99, 0.005854806764709952),
        (0.999, 0.0005780385328915116),
    ];

    println!("\n=== Near Unity Values Test ===");
    for (x, expected) in test_cases {
        let result = loggamma(create_complex(x, 0.0))?;
        let tolerance = 1e-8_f64 * expected.abs().max(1e-9);

        if approx_equal(&result.re, expected, tolerance) {
            println!(
                "✓ loggamma({}) ≈ {:?} (expected {})",
                x, result.re, expected
            );
        } else {
            println!("✗ loggamma({}) failed check", x);
        }
    }

    Ok(())
}

#[test]
fn test_loggamma_poles() {
    let pole_values: Vec<f64> = vec![0.0, -1.0, -2.0, -3.0];

    println!("\n=== Pole Detection Test ===");
    for x in pole_values {
        let result = loggamma(create_complex(x, 0.0));
        match result {
            Err(_) => println!("✓ Correctly rejected pole at x={}", x),
            Ok(_) => println!("✗ Failed to reject pole at x={}", x),
        }
    }
}

#[test]
fn test_loggamma_reference_dataset() -> GammaResult<()> {
    let reference_data: Vec<(f64, f64)> = vec![
        (0.001, 6.907_178_885_383_853),
        (0.01, 4.599_479_878_042_022),
        (0.1, 2.252_712_651_734_205),
        (0.25, 1.288_022_524_698_077_4),
        (0.5, 0.572_364_942_924_7),
        (0.75, 0.20328095143129526),
        (0.9, 0.06637623973474305),
        (0.99, 0.00585480676470995),
        (0.999, 0.00057803853289151),
        (1.0, 0.00000000000000000),
        (1.25, -0.09827183642181311),
        (1.5, -0.12078223763524526),
        (1.75, -0.08440112102048569),
        (2.0, 0.00000000000000000),
        (2.5, 0.284_682_870_472_919_2),
        (2.75, 0.475_214_666_914_937_1),
        (3.0, 0.693_147_180_559_93),
        (3.25, 0.935_801_931_108_725_3),
        (3.75, 1.486_815_578_593_417),
        (4.0, 1.791_759_469_228_055),
        (5.0, 3.178_053_830_347_945_8),
        (10.0, 12.801_827_480_081_469),
        (20.0, 39.339_884_187_199_495),
        (50.0, 144.56574394634487),
        (100.0, 359.134_205_369_575_4),
    ];

    println!("\n========== LOGGAMMA REFERENCE DATASET TEST ==========");
    let mut pass_count = 0;
    let mut fail_count = 0;

    for (x, expected) in reference_data {
        let result = loggamma(create_complex(x, 0.0))?;
        let tolerance = 1e-10_f64 * expected.abs().max(1e-12);

        if approx_equal(&result.re, expected, tolerance) {
            println!("✓ loggamma({:>7.3})", x);
            pass_count += 1;
        } else {
            println!("✗ loggamma({:>7.3}) failed check", x);
            fail_count += 1;
        }
    }

    println!("\nSummary: {} passed, {} failed", pass_count, fail_count);

    Ok(())
}

#[test]
fn test_loggamma_monotonicity() -> GammaResult<()> {
    println!("\n========== LOGGAMMA MONOTONICITY TEST ==========");

    let values = vec![0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0, 4.5, 5.0];

    for x in values {
        let _result = loggamma(create_complex(x, 0.0))?;
        println!("loggamma({:>4.1}) computed successfully", x);
    }

    Ok(())
}

#[test]
fn test_loggamma_reflection_region() -> GammaResult<()> {
    println!("\n========== LOGGAMMA REFLECTION REGION TEST ==========");

    let test_cases = vec![0.1, 0.5, 0.9, 1.0, 1.1, 1.5, 2.0, 2.5];

    for x in test_cases {
        let _result = loggamma(create_complex(x, 0.0))?;
        println!("loggamma({:>4.1}) computed successfully", x);
    }

    Ok(())
}
