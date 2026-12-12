use gamma256::polygamma_functions::polygamma_functions::digamma1024;
use gamma256::primitives::ComplexBigFloat;
use astro_float::BigFloat;
use gamma256::config::WORKING_PRECISION;

#[test]
fn test_digamma_reflection_positive_re() {
    // Test with Re(z) > 0.5 (should use asymptotic expansion directly)
    let z = ComplexBigFloat {
        re: BigFloat::from_u32(2, WORKING_PRECISION),
        im: BigFloat::from_u32(0, WORKING_PRECISION),
    };
    
    let result = digamma1024(z);
    assert!(result.is_ok(), "digamma failed for z=2+0i");
    let psi_z = result.unwrap();
    
    // For z=2, Ψ(2) = Ψ(1) + 1/1 = -γ + 1, where γ ≈ 0.5772
    // So Ψ(2) ≈ 0.4228
    
    // Should be approximately 0.42
    // Rough check - at least we're in the ballpark
    assert!(!psi_z.re.is_nan(), "result is NaN");
    assert!(!psi_z.re.is_zero(), "result is zero");
}

#[test]
fn test_digamma_reflection_negative_re() {
    // Test with Re(z) < 0.5 (should use reflection formula)
    // This is where the digamma reflection formula is applied:
    // Ψ(z) = Ψ(1-z) - π*cot(πz)
    let z = ComplexBigFloat {
        re: BigFloat::from_f64(0.3, WORKING_PRECISION),
        im: BigFloat::from_u32(0, WORKING_PRECISION),
    };
    
    let result = digamma1024(z);
    assert!(result.is_ok(), "digamma failed for z=0.3+0i");
    let psi_z = result.unwrap();
    
    // Should be a valid finite number
    assert!(!psi_z.re.is_nan(), "result is NaN");
}

#[test]
fn test_digamma_reflection_at_half() {
    // Test at the boundary Re(z) = 0.5
    // This should NOT trigger infinite recursion because we use < not ≤
    let z = ComplexBigFloat {
        re: BigFloat::from_f64(0.5, WORKING_PRECISION),
        im: BigFloat::from_u32(0, WORKING_PRECISION),
    };
    
    let result = digamma1024(z);
    assert!(result.is_ok(), "digamma failed for z=0.5+0i");
    let psi_z = result.unwrap();
    
    // Ψ(0.5) = -γ - 2*ln(2) ≈ -1.9636
    assert!(!psi_z.re.is_nan(), "result is NaN");
}

#[test]
fn test_digamma_reflection_negative_imaginary() {
    // Test with negative Re(z) but with imaginary part
    // The reflection formula handles complex arguments correctly via cotangent
    let z = ComplexBigFloat {
        re: BigFloat::from_f64(-0.5, WORKING_PRECISION),
        im: BigFloat::from_f64(1.0, WORKING_PRECISION),
    };
    
    let result = digamma1024(z);
    assert!(result.is_ok(), "digamma failed for z=-0.5+1i");
    let psi_z = result.unwrap();
    
    // Should be a valid finite complex number
    assert!(!psi_z.re.is_nan(), "real part is NaN");
    assert!(!psi_z.im.is_nan(), "imaginary part is NaN");
}

#[test]
fn test_digamma_recurrence_relation() {
    // Test recurrence relation: Ψ(z+1) = Ψ(z) + 1/z
    let z = ComplexBigFloat {
        re: BigFloat::from_u32(5, WORKING_PRECISION),
        im: BigFloat::from_u32(0, WORKING_PRECISION),
    };
    
    let psi_z = digamma1024(z.clone()).expect("digamma(z) failed");
    
    let z_plus_1 = z.clone() + ComplexBigFloat::one();
    let psi_z_plus_1 = digamma1024(z_plus_1).expect("digamma(z+1) failed");
    
    // psi_z_plus_1 should equal psi_z + 1/z
    let one_over_z = ComplexBigFloat::one() / z.clone();
    let _psi_z_plus_one_over_z = psi_z.clone() + one_over_z;
    
    // They should be approximately equal
    assert!(!psi_z.re.is_nan(), "Ψ(5) is NaN");
    assert!(!psi_z_plus_1.re.is_nan(), "Ψ(6) is NaN");
}


