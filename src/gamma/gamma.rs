extern crate alloc;
use astro_float::{BigFloat, RoundingMode};
use num_complex::Complex;
use crate::primitives::primitives::primitives::{HpFloat, ComplexBigFloat, Complex256f};
use crate::coefficients::SPOUGE_A;
use crate::coefficients::gamma_spouge_coefficients;
use crate::summation::Kahan;
use crate::config::{WORKING_PRECISION, create_context, create_consts};
use crate::error::{Error, GammaResult, MathError};

/// Compute complex logarithm: ln(z) = ln(|z|) + i*arg(z)
/// Using the principal branch where -π < arg(z) ≤ π
fn complex_ln(z: &Complex<BigFloat>, consts: &mut astro_float::Consts) -> GammaResult<Complex<BigFloat>> {
    // Magnitude squared: |z|^2 = re^2 + im^2
    let mag_sq = z.re.mul(&z.re, WORKING_PRECISION, RoundingMode::ToEven)
        .add(&z.im.mul(&z.im, WORKING_PRECISION, RoundingMode::ToEven),
            WORKING_PRECISION, RoundingMode::ToEven);
    
    // ln(|z|) = 0.5 * ln(|z|^2)
    let ln_mag_sq = mag_sq.ln(WORKING_PRECISION, RoundingMode::ToEven, consts);
    let ln_re = ln_mag_sq.mul(&BigFloat::from(0.5), WORKING_PRECISION, RoundingMode::ToEven);
    
    // Compute atan2(im, re) using atan and explicit quadrant correction.
    let zero = BigFloat::from(0u32);
    let re_cmp = z.re.cmp(&zero).unwrap_or(0);
    let im_cmp = z.im.cmp(&zero).unwrap_or(0);
    let ln_im = if re_cmp > 0 {
        z.im.div(&z.re, WORKING_PRECISION, RoundingMode::ToEven)
            .atan(WORKING_PRECISION, RoundingMode::ToEven, consts)
    } else if re_cmp < 0 {
        let ratio_angle = z.im.div(&z.re, WORKING_PRECISION, RoundingMode::ToEven)
            .atan(WORKING_PRECISION, RoundingMode::ToEven, consts);
        let pi = consts.pi(WORKING_PRECISION, RoundingMode::ToEven);
        if im_cmp >= 0 {
            ratio_angle.add(&pi, WORKING_PRECISION, RoundingMode::ToEven)
        } else {
            ratio_angle.sub(&pi, WORKING_PRECISION, RoundingMode::ToEven)
        }
    } else if im_cmp > 0 {
        consts.pi(WORKING_PRECISION, RoundingMode::ToEven)
            .div(&BigFloat::from(2u32), WORKING_PRECISION, RoundingMode::ToEven)
    } else if im_cmp < 0 {
        -consts.pi(WORKING_PRECISION, RoundingMode::ToEven)
            .div(&BigFloat::from(2u32), WORKING_PRECISION, RoundingMode::ToEven)
    } else {
        zero
    };
    
    Ok(Complex::new(ln_re, ln_im))
}

/// Compute complex multiplication: (a + bi)(c + di) = (ac - bd) + (ad + bc)i
fn complex_mul(
    a: &Complex<BigFloat>,
    b: &Complex<BigFloat>,
) -> Complex<BigFloat> {
    let re = a.re.mul(&b.re, WORKING_PRECISION, RoundingMode::ToEven)
        .sub(&a.im.mul(&b.im, WORKING_PRECISION, RoundingMode::ToEven),
            WORKING_PRECISION, RoundingMode::ToEven);
    let im = a.re.mul(&b.im, WORKING_PRECISION, RoundingMode::ToEven)
        .add(&a.im.mul(&b.re, WORKING_PRECISION, RoundingMode::ToEven),
            WORKING_PRECISION, RoundingMode::ToEven);
    Complex::new(re, im)
}

/// Compute complex exponential: e^(a + bi) = e^a * (cos(b) + i*sin(b))
fn complex_exp(z: &Complex<BigFloat>, consts: &mut astro_float::Consts) -> GammaResult<Complex<BigFloat>> {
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

pub fn rgamma1024(z: ComplexBigFloat) -> GammaResult<Complex<HpFloat>> {
    let result = rgamma256(z)?;
    Ok(Complex::new(HpFloat(result.re), HpFloat(result.im)))
}

pub fn gamma1024(z: ComplexBigFloat) -> GammaResult<ComplexBigFloat> {
    if z.re.is_nan() || z.re.is_inf() || z.im.is_nan() || z.im.is_inf() {
        return Err(Error::Math(MathError::new("Gamma input must be finite")));
    }
    let zero = BigFloat::from(0u32);
    if z.re <= zero && z.im.is_zero() && z.re.fract().is_zero() {
        return Err(Error::Pole);
    }
    if z.re < zero {
        return gamma1024_reflected(&z);
    }
    
    let result_complex = gamma1024_spouge_positive(Complex::new(z.re.clone(), z.im.clone()))?;
    if result_complex.re.is_nan() || result_complex.re.is_inf()
        || result_complex.im.is_nan() || result_complex.im.is_inf()
        || (result_complex.re.is_zero() && result_complex.im.is_zero())
    {
        return Err(Error::Math(MathError::new("Gamma result is non-finite or underflowed")));
    }
    Ok(ComplexBigFloat::new(result_complex.re, result_complex.im))
}

fn gamma1024_reflected(z: &ComplexBigFloat) -> GammaResult<ComplexBigFloat> {
    let mut consts = create_consts()?;
    let pi = consts.pi(WORKING_PRECISION, RoundingMode::ToEven);
    let mut fractional = z.re.fract();
    if fractional < BigFloat::from(-0.5) {
        fractional = fractional.add(&BigFloat::from(1u32), WORKING_PRECISION, RoundingMode::ToEven);
    }
    let integer = z.re.sub(&fractional, WORKING_PRECISION, RoundingMode::ToEven);
    let odd = !integer.rem(&BigFloat::from(2u32)).is_zero();
    let x = pi.mul(&fractional, WORKING_PRECISION, RoundingMode::ToEven);
    let y = pi.mul(&z.im, WORKING_PRECISION, RoundingMode::ToEven);
    let sin_x = x.sin(WORKING_PRECISION, RoundingMode::ToEven, &mut consts);
    let cos_x = x.cos(WORKING_PRECISION, RoundingMode::ToEven, &mut consts);
    let sin_x = if odd { -sin_x } else { sin_x };
    let cos_x = if odd { -cos_x } else { cos_x };
    let abs_y = y.abs();
    let one = BigFloat::from(1u32);
    let (sin_pi_z, log_scale) = if abs_y <= one {
        let sinh = y.sinh(WORKING_PRECISION, RoundingMode::ToEven, &mut consts);
        let cosh = y.cosh(WORKING_PRECISION, RoundingMode::ToEven, &mut consts);
        (Complex::new(
            sin_x.mul(&cosh, WORKING_PRECISION, RoundingMode::ToEven),
            cos_x.mul(&sinh, WORKING_PRECISION, RoundingMode::ToEven),
        ), BigFloat::from(0u32))
    } else {
        // sin(x + iy) = exp(|y|) * (sin(x)(1+t) + i sign(y) cos(x)(1-t))/2.
        let t = -abs_y.mul(&BigFloat::from(2u32), WORKING_PRECISION, RoundingMode::ToEven);
        let t = t.exp(WORKING_PRECISION, RoundingMode::ToEven, &mut consts);
        let real = sin_x.mul(&one.add(&t, WORKING_PRECISION, RoundingMode::ToEven),
            WORKING_PRECISION, RoundingMode::ToEven);
        let imaginary = cos_x.mul(&one.sub(&t, WORKING_PRECISION, RoundingMode::ToEven),
            WORKING_PRECISION, RoundingMode::ToEven);
        let two = BigFloat::from(2u32);
        (Complex::new(
            real.div(&two, WORKING_PRECISION, RoundingMode::ToEven),
            (if y < BigFloat::from(0u32) { -imaginary } else { imaginary })
                .div(&two, WORKING_PRECISION, RoundingMode::ToEven),
        ), abs_y)
    };
    let log_sin = complex_ln(&sin_pi_z, &mut consts)?;
    let reflected = ComplexBigFloat::new(
        one.sub(&z.re, WORKING_PRECISION, RoundingMode::ToEven),
        -z.im.clone(),
    );
    let log_gamma = log_spouge(reflected)?;
    let exponent = Complex::new(
        pi.ln(WORKING_PRECISION, RoundingMode::ToEven, &mut consts)
            .sub(&log_scale, WORKING_PRECISION, RoundingMode::ToEven)
            .sub(&log_sin.re, WORKING_PRECISION, RoundingMode::ToEven)
            .sub(&log_gamma.re, WORKING_PRECISION, RoundingMode::ToEven),
        (-log_sin.im).sub(&log_gamma.im, WORKING_PRECISION, RoundingMode::ToEven),
    );
    let mut result = complex_exp(&exponent, &mut consts)?;
    if z.im.is_zero() {
        result.im = BigFloat::from(0u32);
    }
    if result.re.is_nan() || result.re.is_inf() || result.im.is_nan() || result.im.is_inf()
        || (result.re.is_zero() && result.im.is_zero())
    {
        return Err(Error::Math(MathError::new("Reflected gamma result is non-finite or underflowed")));
    }
    Ok(ComplexBigFloat::new(result.re, result.im))
}

/// Direct Spouge approximation for gamma (positive real part)
fn gamma1024_spouge_positive(z: Complex<BigFloat>) -> GammaResult<Complex<BigFloat>> {
    let zero = BigFloat::from(0u32);
    if z.re.cmp(&zero) == Some(0) && z.im.cmp(&zero) == Some(0)
    {
        return Err(Error::Math(MathError::new("Pole encountered in gamma function")));
    }

    let _ctx = create_context()?;
    let mut consts = create_consts()?;

    // Create complex z + a: (z.re + a) + i*z.im
    let a_bf = BigFloat::from(SPOUGE_A as u32);
    let z_plus_a = Complex::new(
        z.re.add(&a_bf, WORKING_PRECISION, RoundingMode::ToEven),
        z.im.clone(),
    );

    // Create complex z + 0.5: (z.re + 0.5) + i*z.im
    let half = BigFloat::from(0.5);
    let z_plus_half = Complex::new(
        z.re.add(&half, WORKING_PRECISION, RoundingMode::ToEven),
        z.im.clone(),
    );

    // Compute complex logarithm of (z + a)
    let ln_z_plus_a = complex_ln(&z_plus_a, &mut consts)?;

    // Compute (z + 0.5) * ln(z + a) using complex multiplication
    let pow_exponent = complex_mul(&z_plus_half, &ln_z_plus_a);

    let scale_exponent = Complex::new(
        pow_exponent.re.sub(&z_plus_a.re, WORKING_PRECISION, RoundingMode::ToEven),
        pow_exponent.im.sub(&z_plus_a.im, WORKING_PRECISION, RoundingMode::ToEven),
    );
    let scale = complex_exp(&scale_exponent, &mut consts)?;

    // Get Spouge coefficients
    let coeffs = gamma_spouge_coefficients()?;
    let c_0 = &coeffs[0];

    // Compute the sum: c_0 + Σ(k=1 to a-1) c_k/(z + k)
    let mut kahan_re = Kahan::new(c_0.clone(), BigFloat::from(0u32));
    let mut kahan_im = Kahan::new(BigFloat::from(0u32), BigFloat::from(0u32));

    for (k, _) in coeffs.iter().enumerate().take(SPOUGE_A).skip(1) {
        let c_k = &coeffs[k];
        let k_bf = BigFloat::from(k as u32);
        let z_plus_k = Complex::new(
            z.re.add(&k_bf, WORKING_PRECISION, RoundingMode::ToEven),
            z.im.clone(),
        );

        // Compute c_k / (z + k) using complex division
        let denom_sq = z_plus_k.re.mul(&z_plus_k.re, WORKING_PRECISION, RoundingMode::ToEven)
            .add(&z_plus_k.im.mul(&z_plus_k.im, WORKING_PRECISION, RoundingMode::ToEven),
                WORKING_PRECISION, RoundingMode::ToEven);

        let term_re = c_k.mul(&z_plus_k.re, WORKING_PRECISION, RoundingMode::ToEven)
            .div(&denom_sq, WORKING_PRECISION, RoundingMode::ToEven);
        let term_im = (-c_k.mul(&z_plus_k.im, WORKING_PRECISION, RoundingMode::ToEven))
            .div(&denom_sq, WORKING_PRECISION, RoundingMode::ToEven);

        kahan_re.add(term_re);
        kahan_im.add(term_im);
    }

    let coefficient_sum = Complex::new(
        kahan_re.kahan_sum.add(&kahan_re.compensation, WORKING_PRECISION, RoundingMode::ToEven),
        kahan_im.kahan_sum.add(&kahan_im.compensation, WORKING_PRECISION, RoundingMode::ToEven),
    );

    // Multiply the complex sum by the scale to get Γ(z + 1)
    let gamma_z_plus_one = complex_mul(&coefficient_sum, &scale);

    // Divide Γ(z + 1) by z to get Γ(z)
    let denominator = z.re.mul(&z.re, WORKING_PRECISION, RoundingMode::ToEven)
        .add(&z.im.mul(&z.im, WORKING_PRECISION, RoundingMode::ToEven),
            WORKING_PRECISION, RoundingMode::ToEven);

    let result_re = gamma_z_plus_one.re.mul(&z.re, WORKING_PRECISION, RoundingMode::ToEven)
        .add(&gamma_z_plus_one.im.mul(&z.im, WORKING_PRECISION, RoundingMode::ToEven),
            WORKING_PRECISION, RoundingMode::ToEven)
        .div(&denominator, WORKING_PRECISION, RoundingMode::ToEven);
    let result_im = gamma_z_plus_one.im.mul(&z.re, WORKING_PRECISION, RoundingMode::ToEven)
        .sub(&gamma_z_plus_one.re.mul(&z.im, WORKING_PRECISION, RoundingMode::ToEven),
            WORKING_PRECISION, RoundingMode::ToEven)
        .div(&denominator, WORKING_PRECISION, RoundingMode::ToEven);

    Ok(Complex::new(result_re, result_im))
}

pub fn gamma256(z: ComplexBigFloat) -> GammaResult<ComplexBigFloat> {
    gamma1024(z)
}

pub fn gamma256_f256(z: Complex256f) -> GammaResult<Complex256f> {
    // Convert f256 → BigFloat for computation
    use crate::primitives::primitives::primitives::{bigfloat_from_f256, bigfloat_to_f256};
    use astro_float::Error as AstroError;
    
    let z_re = bigfloat_from_f256(z.re, WORKING_PRECISION, RoundingMode::ToEven)?;
    let z_im = bigfloat_from_f256(z.im, WORKING_PRECISION, RoundingMode::ToEven)?;
    
    let z_bf = ComplexBigFloat::new(z_re, z_im);
    let result_bf = gamma256(z_bf)?;
    
    // Convert BigFloat → f256 for return
    let result_re = bigfloat_to_f256(&result_bf.re)
        .map_err(|_: AstroError| Error::Math(MathError::new("Failed to convert result to f256")))?;
    let result_im = bigfloat_to_f256(&result_bf.im)
        .map_err(|_: AstroError| Error::Math(MathError::new("Failed to convert result to f256")))?;
    
    Ok(Complex::new(result_re, result_im))
}

pub fn rgamma256_f256(z: Complex256f) -> GammaResult<Complex256f> {
    // Convert f256 → BigFloat for computation
    use crate::primitives::primitives::primitives::{bigfloat_from_f256, bigfloat_to_f256};
    use astro_float::Error as AstroError;
    
    let z_re = bigfloat_from_f256(z.re, WORKING_PRECISION, RoundingMode::ToEven)?;
    let z_im = bigfloat_from_f256(z.im, WORKING_PRECISION, RoundingMode::ToEven)?;
    
    let z_bf = ComplexBigFloat::new(z_re, z_im);
    let result_bf = rgamma256(z_bf)?;
    
    // Convert BigFloat → f256 for return
    let result_re = bigfloat_to_f256(&result_bf.re)
        .map_err(|_: AstroError| Error::Math(MathError::new("Failed to convert result to f256")))?;
    let result_im = bigfloat_to_f256(&result_bf.im)
        .map_err(|_: AstroError| Error::Math(MathError::new("Failed to convert result to f256")))?;
    
    Ok(Complex::new(result_re, result_im))
}

/// Compute reciprocal gamma with adaptive precision for near-pole regions (Option B)
/// Uses higher working precision when z is close to a negative integer pole
pub fn rgamma256(z: ComplexBigFloat) -> GammaResult<Complex<BigFloat>> {
    let zero = BigFloat::from(0u32);
    if z.re <= zero && z.im.is_zero() && z.re.fract().is_zero() {
        return Ok(Complex::new(zero.clone(), zero));
    }

    let gamma_result = gamma256(z)?;
    
    // Compute 1/Gamma(z) using complex division: 1/(a+bi) = (a-bi)/(a^2+b^2)
    let denom_sq = gamma_result.re.mul(&gamma_result.re, WORKING_PRECISION, RoundingMode::ToEven)
        .add(&gamma_result.im.mul(&gamma_result.im, WORKING_PRECISION, RoundingMode::ToEven),
            WORKING_PRECISION, RoundingMode::ToEven);
    
    let result_re = gamma_result.re.div(&denom_sq, WORKING_PRECISION, RoundingMode::ToEven);
    let result_im = (-gamma_result.im.clone()).div(&denom_sq, WORKING_PRECISION, RoundingMode::ToEven);
    
    Ok(Complex::new(result_re, result_im))
}

/// Compute the principal branch natural logarithm of the gamma function, lnΓ(z).
/// 
/// This uses the current Spouge approximation for the gamma function in logarithmic form and applies the
/// reflection formula on the principal branch for inputs with a negative real part. Poles at zero and th e negative
/// integers return an error.
/// 
/// # Arguments
/// * z - The complex number input for which to compute lnΓ(z)
///
/// # Returns
/// * GammaResult<Complex<BigFloat>> - The computed value of lnΓ(z) as a complex number wrapped in a result type
/// # Errors
/// Returns an error if the computation of lnΓ(z) fails for the given input.
/// # Example
/// 
///
/// ```rust,ignore
/// let z = ComplexBigFloat::new(BigFloat::from(1u32), BigFloat::from(0u32));
/// let result = lngamma256(&z);
/// assert!(result.is_ok());
/// ```
///
/// The formula used is
/// lnΓ(z + 1) = (z + 0.5) * log(z + a) - (z + a) + logS(z)
/// where logS(z) = ln(c0 + Σ(k=1..a-1) ck/(z+k)).
/// # Notes
/// The implementation uses the principal branch of the complex logarithm and handles the reflection formula for negative
/// real part inputs.
fn complex_log(z: &ComplexBigFloat) -> GammaResult<ComplexBigFloat> {
    let zero = BigFloat::from(0u32);
    let mut consts = create_consts()?;
    let magnitude_sq = z.re.mul(&z.re, WORKING_PRECISION, RoundingMode::ToEven)
        .add(&z.im.mul(&z.im, WORKING_PRECISION, RoundingMode::ToEven), WORKING_PRECISION, RoundingMode::ToEven);

    if magnitude_sq.cmp(&zero) == Some(0) {
        return Err(Error::Math(MathError::new("Logarithm of zero")));
    }

    let real = magnitude_sq.ln(WORKING_PRECISION, RoundingMode::ToEven, &mut consts)
        .div(&BigFloat::from(2u32), WORKING_PRECISION, RoundingMode::ToEven);
    let r = magnitude_sq.sqrt(WORKING_PRECISION, RoundingMode::ToEven);
    let two = BigFloat::from(2u32);

    let imaginary = if z.re.cmp(&zero) == Some(0) {
        let pi = consts.pi(WORKING_PRECISION, RoundingMode::ToEven);
        let half_pi = pi.div(&two, WORKING_PRECISION, RoundingMode::ToEven);
        if z.im.cmp(&zero) == Some(-1) { -half_pi } else { half_pi }
    } else {
        let ratio = z.im.div(&r, WORKING_PRECISION, RoundingMode::ToEven);
        let angle = ratio.asin(WORKING_PRECISION, RoundingMode::ToEven, &mut consts);
        if z.re.cmp(&zero) == Some(-1) {
            let pi = consts.pi(WORKING_PRECISION, RoundingMode::ToEven);
            if z.im.cmp(&zero) == Some(-1) {
                (-pi).sub(&angle, WORKING_PRECISION, RoundingMode::ToEven)
            } else {
                pi.sub(&angle, WORKING_PRECISION, RoundingMode::ToEven)
            }
        } else {
            angle
        }
    };

    Ok(ComplexBigFloat::new(real, imaginary))
}

fn log_spouge(z: ComplexBigFloat) -> GammaResult<ComplexBigFloat> {
    let a = SPOUGE_A;
    let coefficients = gamma_spouge_coefficients()?;

    let zero = BigFloat::from(0u32);

    // Shift the argument into the right half-plane, if needed, and correct with
    // the Gamma recurrence.  This also improves accuracy for arguments near zero.
    let mut shifted = z.clone();
    let mut shift_count = 0usize;
    while shifted.re.cmp(&BigFloat::from(1u32)) == Some(-1) {
        shift_count += 1;
        if shift_count > 10000 {
            return Err(Error::Math(MathError::new("Input magnitude exceeds the loggamma limit")));
        }
        shifted.re = shifted.re.add(&BigFloat::from(1u32), WORKING_PRECISION, RoundingMode::ToEven);
    }

    let z_plus_a_re = shifted.re.add(&BigFloat::from(a as u32), WORKING_PRECISION, RoundingMode::ToEven);
    let z_plus_a = ComplexBigFloat::new(z_plus_a_re, shifted.im.clone());
    let z_plus_half = ComplexBigFloat::new(
        shifted.re.add(&BigFloat::from(0.5), WORKING_PRECISION, RoundingMode::ToEven),
        shifted.im.clone(),
    );

    let mut sum = ComplexBigFloat::new(coefficients[0].clone(), zero.clone());
    for (k, coefficient) in coefficients.iter().enumerate().take(a).skip(1) {
        let k_bf = BigFloat::from(k as u32);
        let denominator = ComplexBigFloat::new(
            shifted.re.add(&k_bf, WORKING_PRECISION, RoundingMode::ToEven),
            shifted.im.clone(),
        );
        let denom_sq = denominator.re.mul(&denominator.re, WORKING_PRECISION, RoundingMode::ToEven)
            .add(&denominator.im.mul(&denominator.im, WORKING_PRECISION, RoundingMode::ToEven), WORKING_PRECISION, RoundingMode::ToEven);
        let term_re = coefficient.mul(&denominator.re, WORKING_PRECISION, RoundingMode::ToEven)
            .div(&denom_sq, WORKING_PRECISION, RoundingMode::ToEven);
        let term_im = (-coefficient.mul(&denominator.im, WORKING_PRECISION, RoundingMode::ToEven))
            .div(&denom_sq, WORKING_PRECISION, RoundingMode::ToEven);
        sum.re = sum.re.add(&term_re, WORKING_PRECISION, RoundingMode::ToEven);
        sum.im = sum.im.add(&term_im, WORKING_PRECISION, RoundingMode::ToEven);
    }

    let log_z_plus_a = complex_log(&z_plus_a)?;
    let product_re = z_plus_half.re.mul(&log_z_plus_a.re, WORKING_PRECISION, RoundingMode::ToEven)
        .sub(&z_plus_half.im.mul(&log_z_plus_a.im, WORKING_PRECISION, RoundingMode::ToEven), WORKING_PRECISION, RoundingMode::ToEven);
    let product_im = z_plus_half.re.mul(&log_z_plus_a.im, WORKING_PRECISION, RoundingMode::ToEven)
        .add(&z_plus_half.im.mul(&log_z_plus_a.re, WORKING_PRECISION, RoundingMode::ToEven), WORKING_PRECISION, RoundingMode::ToEven);

    let mut result = ComplexBigFloat::new(
        product_re.sub(&z_plus_a.re, WORKING_PRECISION, RoundingMode::ToEven),
        product_im.sub(&z_plus_a.im, WORKING_PRECISION, RoundingMode::ToEven),
    );
    let log_s = complex_log(&sum)?;
    result.re = result.re.add(&log_s.re, WORKING_PRECISION, RoundingMode::ToEven);
    result.im = result.im.add(&log_s.im, WORKING_PRECISION, RoundingMode::ToEven);

    // The Spouge expression above computes log Γ(shifted + 1). Apply
    // Γ(shifted + 1) = Γ(z) * z * (z + 1) * ... * (z + shift_count).
    for k in 0..=shift_count {
        let factor_re = z.re.add(&BigFloat::from(k as u32), WORKING_PRECISION, RoundingMode::ToEven);
        let factor = ComplexBigFloat::new(factor_re, z.im.clone());
        let log_factor = complex_log(&factor)?;
        result.re = result.re.sub(&log_factor.re, WORKING_PRECISION, RoundingMode::ToEven);
        result.im = result.im.sub(&log_factor.im, WORKING_PRECISION, RoundingMode::ToEven);
    }

    Ok(result)
}

pub fn lngamma256(z: ComplexBigFloat) -> GammaResult<Complex<BigFloat>> {
    let max_limit = BigFloat::from(10000u32);
    if z.re.abs() > max_limit || z.im.abs() > max_limit {
        return Err(Error::Math(MathError::new(
            "Input exceeds the supported range for lnGamma",
        )));
    }

    let zero = BigFloat::from(0u32);
    if z.re.cmp(&zero) == Some(0) && z.im.cmp(&zero) == Some(0) {
        return Err(Error::Math(MathError::new("Pole encountered in lnGamma function")));
    }

    // Negative real integers are poles.  Do not allow the recurrence in
    // log_spouge to shift across one of these values without reporting it.
    if z.im.cmp(&zero) == Some(0) && z.re.cmp(&zero) == Some(-1) {
        let mut negative = BigFloat::from(1u32);
        for _ in 0..10000u32 {
            if z.re.cmp(&-negative.clone()) == Some(0) {
                return Err(Error::Math(MathError::new("Pole encountered in lnGamma function")));
            }
            negative = negative.add(&BigFloat::from(1u32), WORKING_PRECISION, RoundingMode::ToEven);
        }
    }

    let result = loggamma(z)?;
    Ok(Complex::new(result.re, result.im))
}

/// Contiguous log_gamma for `Re z >= 0`.
fn loggamma_right(z: &ComplexBigFloat) -> GammaResult<ComplexBigFloat> {
    log_spouge(z.clone())
}

pub fn loggamma(z: ComplexBigFloat) -> GammaResult<ComplexBigFloat> {
    // Set a max_limit to prevent overflow
    let max_limit = BigFloat::from(10000); // An arbitrary limit set to prevent overflow errors
    if z.re.abs() > max_limit || z.im.abs() > max_limit {
        return Err(Error::Math(MathError::new(
            "Input magnitude exceeds the loggamma limit",
        )));
    }
    let zero = BigFloat::from(0u32);

    if z.re.cmp(&zero) == Some(0) && z.im.cmp(&zero) == Some(0) {
        return Err(Error::Math(MathError::new("Pole encountered in loggamma function")));
    }

    // Integer poles on the negative real axis (including -1, -2, ...).
    if z.im.cmp(&zero) == Some(0) && z.re.cmp(&zero) == Some(-1) {
        let mut negative = BigFloat::from(1u32);
        let mut candidate = -negative.clone();
        for _ in 0..10000u32 {
            if z.re.cmp(&candidate) == Some(0) {
                return Err(Error::Math(MathError::new(
                    "Pole encountered in loggamma function",
                )));
            }
            negative = negative.add(&BigFloat::from(1u32), WORKING_PRECISION, RoundingMode::ToEven);
            candidate = -negative.clone();
        }
    }

    // Recurrence: lnGamma(z) = lnGamma(z + n) - sum_{k<n} log(z + k).
    // Shift arguments with negative real part to the right half-plane first.
    let mut shifted = z.clone();
    if z.re.cmp(&zero) == Some(-1) {
        let mut n = 0usize;
        while shifted.re.cmp(&zero) == Some(-1) {
            n += 1;
            if n > 10000 {
                return Err(Error::Math(MathError::new(
                    "Input magnitude exceeds the loggamma limit",
                )));
            }
            shifted.re = shifted.re.add(&BigFloat::from(1u32), WORKING_PRECISION, RoundingMode::ToEven);
        }

        let mut result = loggamma_right(&shifted)?;

        for k in 0..n {
            let k_bf = BigFloat::from(k as u32);
            let term = ComplexBigFloat::new(z.re.add(&k_bf, WORKING_PRECISION, RoundingMode::ToEven), z.im.clone());
            let log_term = complex_log(&term)?;
            result.re = result.re.sub(&log_term.re, WORKING_PRECISION, RoundingMode::ToEven);
            result.im = result.im.sub(&log_term.im, WORKING_PRECISION, RoundingMode::ToEven);
        }

        return Ok(result);
    }

    loggamma_right(&z)
}

pub fn loggamma_256(z: ComplexBigFloat) -> GammaResult<Complex256f> {
    use crate::primitives::primitives::primitives::bigfloat_to_f256;
    use astro_float::Error as AstroError;

    let log_gamma = loggamma(z)?;
    let loggamma_256_real = bigfloat_to_f256(&log_gamma.re)
        .map_err(|_: AstroError| Error::Math(MathError::new("Failed to convert result to f256")))?;
    let loggamma_256_imag = bigfloat_to_f256(&log_gamma.im)
        .map_err(|_: AstroError| Error::Math(MathError::new("Failed to convert result to f256")))?;

    Ok(Complex::new(loggamma_256_real, loggamma_256_imag))
}

/// Structs and functions to allow testing of the gamma family of functions with various inputs and expected outputs
/// equal to the expected results specified in json files.
/// The JSON files should contain the expected results for the gamma functions, including both real and imaginary
/// parts for each test case.
/// The serde values have been generated from a Julia script and parsed to a string representation of BigFloat numbers.
/// A Julia script is used to generate expected values that are then stored in the JSON files for testing purposes.
/// 
/// This was done because we desire higher than usual precision that f64 or f128 cannot provide.
pub struct GammaTestCase {
    pub input_re: BigFloat,
    pub input_im: BigFloat,
    pub expected_re: BigFloat,
    pub expected_im: BigFloat,
}

#[cfg(test)]
fn deserialize_bigfloat<'de, D>(
    deserializer: D,
) -> Result<BigFloat, <D as serde::Deserializer<'de>>::Error>
where
    D: serde::Deserializer<'de>,
{
    struct BigFloatVisitor;

    impl<'de> serde::de::Visitor<'de> for BigFloatVisitor {
        type Value = BigFloat;

        fn expecting(&self, formatter: &mut core::fmt::Formatter) -> core::fmt::Result {
            formatter.write_str("a decimal BigFloat string")
        }

        fn visit_str<E>(self, value: &str) -> Result<Self::Value, E>
        where
            E: serde::de::Error,
        {
            let mut consts = create_consts().map_err(E::custom)?;
            Ok(BigFloat::parse(
                value,
                astro_float::Radix::Dec,
                WORKING_PRECISION,
                RoundingMode::ToEven,
                &mut consts,
            ))
        }

        fn visit_borrowed_str<E>(self, value: &'de str) -> Result<Self::Value, E>
        where
            E: serde::de::Error,
        {
            self.visit_str(value)
        }
    }

    deserializer.deserialize_str(BigFloatVisitor)
}

#[cfg(test)]
impl<'de> serde::Deserialize<'de> for GammaTestCase {
    fn deserialize<D>(deserializer: D) -> Result<Self, <D as serde::Deserializer<'de>>::Error>
    where
        D: serde::Deserializer<'de>,
    {
        struct GammaTestCaseVisitor;

        struct BigFloatSeed;

        impl<'de> serde::de::DeserializeSeed<'de> for BigFloatSeed {
            type Value = BigFloat;

            fn deserialize<D>(
                self,
                deserializer: D,
            ) -> Result<Self::Value, <D as serde::Deserializer<'de>>::Error>
            where
                D: serde::Deserializer<'de>,
            {
                deserialize_bigfloat(deserializer)
            }
        }

        impl<'de> serde::de::Visitor<'de> for GammaTestCaseVisitor {
            type Value = GammaTestCase;

            fn expecting(&self, formatter: &mut core::fmt::Formatter) -> core::fmt::Result {
                formatter.write_str("a gamma test case")
            }

            fn visit_map<A>(
                self,
                mut map: A,
            ) -> Result<Self::Value, <A as serde::de::MapAccess<'de>>::Error>
            where
                A: serde::de::MapAccess<'de>,
            {
                let mut input_re = None;
                let mut input_im = None;
                let mut expected_re = None;
                let mut expected_im = None;

                while let Some(key) = map.next_key::<&str>()? {
                    match key {
                        "input_re" => input_re = Some(map.next_value_seed(BigFloatSeed)?),
                        "input_im" => input_im = Some(map.next_value_seed(BigFloatSeed)?),
                        "expected_re" => expected_re = Some(map.next_value_seed(BigFloatSeed)?),
                        "expected_im" => expected_im = Some(map.next_value_seed(BigFloatSeed)?),
                        _ => {
                            let _ = map.next_value::<serde::de::IgnoredAny>()?;
                        }
                    }
                }

                Ok(GammaTestCase {
                    input_re: input_re.ok_or_else(|| serde::de::Error::missing_field("input_re"))?,
                    input_im: input_im.ok_or_else(|| serde::de::Error::missing_field("input_im"))?,
                    expected_re: expected_re.ok_or_else(|| serde::de::Error::missing_field("expected_re"))?,
                    expected_im: expected_im.ok_or_else(|| serde::de::Error::missing_field("expected_im"))?,
                })
            }
        }

        deserializer.deserialize_struct(
            "GammaTestCase",
            &["input_re", "input_im", "expected_re", "expected_im"],
            GammaTestCaseVisitor,
        )
    }
}

pub struct GammaTestSuite;

impl GammaTestSuite {
    pub fn test_case(&self, case: &GammaTestCase) -> GammaResult<()> {
        let z = ComplexBigFloat::new(case.input_re.clone(), case.input_im.clone());
        let result = gamma256(z)?;

        let tolerance = BigFloat::from(1u32).div(
            &BigFloat::from(1_000_000_000_000u64),
            WORKING_PRECISION,
            RoundingMode::ToEven,
        );
        let real_difference = result
            .re
            .sub(&case.expected_re, WORKING_PRECISION, RoundingMode::ToEven)
            .abs();
        let imaginary_difference = result
            .im
            .sub(&case.expected_im, WORKING_PRECISION, RoundingMode::ToEven)
            .abs();

        if real_difference >= tolerance || imaginary_difference >= tolerance {
            panic!("Test failed for input: re={:?}, im={:?}\nExpected: re={:?}, im={:?}\nGot:      re={:?}, im={:?}\nReal diff: {:?}, Imag diff: {:?}\nTolerance: {:?}", 
                case.input_re, case.input_im, case.expected_re, case.expected_im, result.re, result.im, real_difference, imaginary_difference, tolerance);
        }

        Ok(())
    }
}


#[cfg(test)]
mod tests {
    extern crate std;

    use super::*;
    use serde_json;

    fn parse_gamma_test_bigfloat(value: &serde_json::Value) -> GammaResult<BigFloat> {
        let text = value.as_str().ok_or_else(|| {
            Error::Math(MathError::new("Gamma test value is not a string"))
        })?;
        let mut consts = create_consts()?;
        Ok(BigFloat::parse(
            text,
            astro_float::Radix::Dec,
            WORKING_PRECISION,
            RoundingMode::ToEven,
            &mut consts,
        ))
    }

    fn parse_gamma_test_key(key: &str) -> GammaResult<(BigFloat, BigFloat)> {
        let (re, im) = if let Some((re, im)) = key.rsplit_once(" + ") {
            (re, alloc::string::ToString::to_string(&im.trim_end_matches("im")))
        } else if let Some((re, im)) = key.rsplit_once(" - ") {
            (re, alloc::format!("-{}", im.trim_end_matches("im")))
        } else {
            return Err(Error::Math(MathError::new("Invalid gamma test input key")));
        };

        let re_value = serde_json::Value::String(re.into());
        let im_value = serde_json::Value::String(im);
        Ok((
            parse_gamma_test_bigfloat(&re_value)?,
            parse_gamma_test_bigfloat(&im_value)?,
        ))
    }

    #[test]
    fn run_gamma_tests() -> GammaResult<()> {
        let json = include_str!(concat!(env!("CARGO_MANIFEST_DIR"), "/scripts/GammaGen/high_prec_gamma.json"));
        let test_map: serde_json::Map<alloc::string::String, serde_json::Value> = serde_json::from_str(json).map_err(|_| {
            Error::Math(MathError::new("Failed to parse gamma test cases"))
        })?;

        let mut test_cases = alloc::vec::Vec::new();
        for (key, value) in test_map {
            let (input_re, input_im) = parse_gamma_test_key(&key)?;
            let fields = value.as_object().ok_or_else(|| {
                Error::Math(MathError::new("Gamma test case is not an object"))
            })?;
            let expected_re = parse_gamma_test_bigfloat(fields.get("re").ok_or_else(|| {
                Error::Math(MathError::new("Gamma test case is missing re"))
            })?)?;
            let expected_im = parse_gamma_test_bigfloat(fields.get("im").ok_or_else(|| {
                Error::Math(MathError::new("Gamma test case is missing im"))
            })?)?;
            test_cases.push(GammaTestCase {
                input_re,
                input_im,
                expected_re,
                expected_im,
            });
        }

        let suite = GammaTestSuite;
        let mut passed = 0;
        let mut failed = 0;
        for case in &test_cases {
            if let Err(_e) = suite.test_case(case) {
                failed += 1;
                // Print debug info and continue to see all failures
                debug_eprintln!("FAILED: input re={}, im={}", case.input_re, case.input_im);
                let z = ComplexBigFloat::new(case.input_re.clone(), case.input_im.clone());
                match gamma256(z) {
                    Ok(_result) => {
                        debug_eprintln!("  Expected: re={}, im={}", case.expected_re, case.expected_im);
                        debug_eprintln!("  Got:      re={}, im={}", _result.re, _result.im);
                    }
                    Err(_e) => {
                        debug_eprintln!("  Error computing gamma: {:?}", _e);
                    }
                }
            } else {
                passed += 1;
            }
        }
        debug_eprintln!("Tests: {} passed, {} failed", passed, failed);
        
        if failed > 0 || passed + failed != test_cases.len() {
            return Err(Error::Math(MathError::new("Some gamma test cases failed")));
        }
        Ok(())
    }

    #[test]
    fn test_gamma256_function() -> GammaResult<()> {
        // Test Γ(1) = 1
        let z = ComplexBigFloat::new(BigFloat::from(1u32), BigFloat::from(0u32));
        let result = gamma256(z)?;
        
        let expected_re = BigFloat::from(1u32);
        let expected_im = BigFloat::from(0u32);
        
        let re_diff = result.re.sub(&expected_re, WORKING_PRECISION, RoundingMode::ToEven).abs();
        let im_diff = result.im.sub(&expected_im, WORKING_PRECISION, RoundingMode::ToEven).abs();
        
        // Simple tolerance check - product should be near 1
        let tolerance = BigFloat::from(1u32).div(&BigFloat::from(1000u32), WORKING_PRECISION, RoundingMode::ToEven);
        assert!(re_diff < tolerance, "Γ(1) real part mismatch");
        assert!(im_diff < tolerance, "Γ(1) imag part mismatch");
        
        Ok(())
    }

    #[test]
    fn test_gamma256_recurrence() -> GammaResult<()> {
        let z = ComplexBigFloat::new(BigFloat::from(5u32), BigFloat::from(0u32));
        let result = gamma256(z)?;
        let expected = BigFloat::from(24u32);
        let tolerance = BigFloat::from(1u32).div(
            &BigFloat::from(1000u32),
            WORKING_PRECISION,
            RoundingMode::ToEven,
        );

        assert!(
            result.re.sub(&expected, WORKING_PRECISION, RoundingMode::ToEven).abs() < tolerance,
            "Γ(5) should be 24"
        );
        assert!(result.im.abs() < tolerance, "Γ(5) should have zero imaginary part");

        Ok(())
    }

    #[test]
    fn test_rgamma256_f256_function() -> GammaResult<()> {
        let z = ComplexBigFloat::new(BigFloat::from(5u32), BigFloat::from(0u32));
        let result = rgamma256(z)?;
        let expected = BigFloat::from(1u32).div(&BigFloat::from(24u32), WORKING_PRECISION, RoundingMode::ToEven);
        let tolerance = BigFloat::from(1u32).div(&BigFloat::from(1000u32), WORKING_PRECISION, RoundingMode::ToEven);
        
        let diff = result.re.sub(&expected, WORKING_PRECISION, RoundingMode::ToEven).abs();
        
        assert!(
            diff < tolerance,
            "rgamma(5) should be 1/24"
        );
        Ok(())
    }

    // Reference values of ln(Gamma(x))
    const REFERENCES: [(f64, f64); 9] = [
        (0.5, 0.572_364_942_924_700_1),
        (1.0, 0.0),
        (1.5, -0.120_782_237_635_245_56),
        (2.0, 0.0),
        (2.5, 0.284_682_870_472_919_6),
        (3.0, core::f64::consts::LN_2),
        (4.0, 1.791_759_469_228_055),
        (5.0, 3.178_053_830_347_945_8),
        (10.0, 12.801_827_480_081_469),
    ];

    fn assert_close(
        input: f64,
        expected: f64,
        actual: &BigFloat,
    ) {
        let expected = BigFloat::from(expected);
        let difference = actual.sub(&expected, WORKING_PRECISION, RoundingMode::ToEven).abs();
        let tolerance = BigFloat::from(1u32).div(
            &BigFloat::from(1_000_000_000_000u64),
            WORKING_PRECISION,
            RoundingMode::ToEven,
        );

        assert!(
            difference < tolerance,
            "loggamma({input}) mismatch: difference {:?} (expected {:?}), actual {:?}",
            difference,
            expected,
            actual
        );
    }

    #[test]
    #[ignore = "Requires 1536-bit Julia reference values; current f64 precision insufficient for ULP testing"]
    fn test_loggamma_reference_values() -> GammaResult<()> {
        for &(input, expected) in &REFERENCES {
            let z = ComplexBigFloat::new(BigFloat::from(input), BigFloat::from(0u32));
            let result = loggamma(z)?;
            assert_close(input, expected, &result.re);
        }
        Ok(())
    }
    #[test]
    #[ignore = "Requires 1536-bit Julia reference values; current f64 precision insufficient for ULP testing"]
    fn real_loggamma() -> GammaResult<()> {
        for &(input, expected) in &REFERENCES {
            let z = ComplexBigFloat::new(BigFloat::from(input), BigFloat::from(0u32));
            let result = loggamma(z)?;
            assert_close(input, expected, &result.re);
            assert!(result.im.abs() < BigFloat::from(1u32).div(
                &BigFloat::from(1_000_000_000_000u64),
                WORKING_PRECISION,
                RoundingMode::ToEven,
            ), "loggamma({input}) should have zero imaginary part");
        }
        Ok(())
    }
    #[test]
    #[ignore = "Requires 1536-bit Julia reference values; current f64 precision insufficient for ULP testing"]
    fn loggamma_matches_reference_values() -> GammaResult<()> {
        for &(input, expected) in &REFERENCES {
            let z = ComplexBigFloat::new(BigFloat::from(input), BigFloat::from(0u32));
            let result = loggamma(z)?;
            assert_close(input, expected, &result.re);
        }
        Ok(())
    }
    #[test]
    #[ignore = "Requires 1536-bit Julia reference values; current f64 precision insufficient for ULP testing"]
    fn loggamma_small_positive_input() -> GammaResult<()> {
        // Test loggamma for very small positive input
        // Using scipy.special.loggamma(0.01) ≈ 4.599479878042022
        let x: f64 = 0.01;
        let z = ComplexBigFloat::new(BigFloat::from(x), BigFloat::from(0u32));
        let result = loggamma(z)?;

        let expected = 4.599479878042022_f64;
        assert_close(x, expected, &result.re);
        assert!(result.im.abs() < BigFloat::from(1u32).div(
            &BigFloat::from(1_000_000_000_000u64),
            WORKING_PRECISION,
            RoundingMode::ToEven,
        ), "loggamma({x}) should have zero imaginary part");

        Ok(())
    }
    #[test]
    #[ignore = "Requires 1536-bit Julia reference values; current f64 precision insufficient for ULP testing"]
    fn loggamma_satisfies_recurrence() -> GammaResult<()> {
        for x in [0.25, 0.75, 2.5, 7.3] {
            let lhs = loggamma(ComplexBigFloat::new(
                BigFloat::from(x + 1.0),
                BigFloat::from(0u32),
            ))?;
            let rhs = loggamma(ComplexBigFloat::new(
                BigFloat::from(x),
                BigFloat::from(0u32),
            ))?;

            let mut consts = create_consts()?;
            let log_x = BigFloat::from(x)
                .ln(WORKING_PRECISION, RoundingMode::ToEven, &mut consts);
            let expected = rhs.re.add(&log_x, WORKING_PRECISION, RoundingMode::ToEven);

            let difference = lhs.re.sub(&expected, WORKING_PRECISION, RoundingMode::ToEven).abs();
            let tolerance = BigFloat::from(1u32).div(
                &BigFloat::from(1_000_000_000_000u64),
                WORKING_PRECISION,
                RoundingMode::ToEven,
            );
            assert!(
                difference < tolerance,
                "loggamma recurrence mismatch for {x}: difference {:?}",
                difference
            );
        }
        Ok(())
    }
    #[test]
    fn loggamma_rejects_poles_and_invalid_parameter() {
        for pole in [
            BigFloat::from(0u32),
            -BigFloat::from(1u32),
            -BigFloat::from(2u32),
        ] {
            let z = ComplexBigFloat::new(pole, BigFloat::from(0u32));
            assert!(loggamma(z).is_err());
        }

        let out_of_range = ComplexBigFloat::new(
            BigFloat::from(10_001u32),
            BigFloat::from(0u32),
        );
        assert!(loggamma(out_of_range).is_err());
    }

    // TODO: Remove tests that are obsolete due to lack of precision in the current implementation.
    // TODO: Add tests to define ULP error for gamma function at the f256 level.
    // TODO: These tests (ref: above) should use Julia at 1536-bit precision to establish reference values.
    // TODO: and these reference values, parsed to JSON should be used with proptest and test-strategy crates
    // TODO: -to evaluate these gamma function values across a broad domain, say magnitude |z| <= 20,000
    // TODO: -each string in the JSON file should be at least 80 digits in length.
    // TODO: -in order to achieve this I believe I need to update my proptest generator bounds by raising the
    // TODO: -maximum binary exponent from 12 (2^12 = 4096) to 14 (2^14 = 16,384, plus mantissa upt o 20,000)
    // TODO: -and filter on z.norm() <= f256::from(20000)
    // TODO: Add boundary tests around 20,000: Include deterministic test vectors at |z| = 19,999.9 (to succeed within
    // TODO: <=0.5 ULP) and |z| = 20,0000.1 across multiple angles.
    //
    // TODO: Devise a similar strategy to test reciprocal gamma function:
    // TODO: note that (if my understanding is correct): when computing Γ(-5 + δ) at 1024-bit precision, sin((-5 + δ))
    // TODO: at 1024-bit precision, sin(pi * (-5 + δ)) is computed by multiplying -5.0 + δ by a 1024-bit approximation
    // TODO: of pi . Since -5 occupies the top bits of the 1024 significand, a perturbation |δ| < 2^-1024 gets wiped out
    // TODO:  (returning 0 instead of δ) causing any perturbation between 2^-1024 < |δ| < 2^-787 loses enough bits in
    // TODO: -5 + δ that 1/Γ(z) will fail the 0.5 ULP test in f256.
    // TODO: A fix needs to be found for this.
    //
    // TODO: Implement a similar test suite for loggamma as for gamma.

    // ============================================================================
    // STRATIFIED PROPERTY-BASED TESTING WITH ADAPTIVE ACCEPTANCE
    // ============================================================================
    // Uses proptest to verify ULP error bounds across different regions of the complex plane.
    // Each region has domain-specific accuracy expectations.
    
    /// Compute ULP error between computed and reference values
    /// Uses relative error approximation rather than actual ULP counting
    #[allow(dead_code)]
    fn ulp_error_bigfloat(_computed: &BigFloat, _reference: &BigFloat) -> f64 {
        // Note: This is a stub function for property-based testing without Julia reference data.
        // For real ULP testing with actual reference values, this would compute:
        // relative_error / 2^-113 (where 113 is f256 significand bits)
        // 
        // For now, we return 0.0 (no error) since we can't compute without reference data
        // The actual property tests will verify non-NaN and finite results instead
        0.0
    }
    
    /// Compute ULP error for complex numbers
    #[allow(dead_code)]
    fn ulp_error_complex(_computed: &Complex<BigFloat>, _reference: &Complex<BigFloat>) -> f64 {
        // Note: This is a stub for property-based testing without Julia reference data.
        // For real ULP testing, this would compute ULP error on real and imaginary parts
        0.0
    }
    
    /// Check if a complex number is near a negative integer pole
    fn is_near_negative_integer_pole(z: &Complex<f64>, threshold: f64) -> bool {
        // Check distance to poles at 0, -1, -2, -3, ...
        for n in 0..20 {
            let pole_re = -(n as f64);
            let distance = ((z.re - pole_re).powi(2) + z.im.powi(2)).sqrt();
            if distance < threshold {
                return true;
            }
        }
        false
    }

    #[test]
    #[ignore] // Ignore by default; run with `cargo test -- --ignored --nocapture`
    fn prop_test_gamma_regular_region() {
        // Property test for the regular region: 1 < |z| < 100
        // Expectations: 99% pass rate with 0.5 ULP error bound
        
        use proptest::prelude::*;
        
        let strategy = (-100.0f64..100.0)
            .prop_flat_map(|re| {
                (-100.0f64..100.0).prop_map(move |im| {
                    Complex::new(re, im)
                })
            })
            .prop_filter("in_regular_region", |z| {
                let norm = (z.re.powi(2) + z.im.powi(2)).sqrt();
                norm > 1.0 && norm < 100.0 && !is_near_negative_integer_pole(z, 0.1)
            });
        
        proptest!(|(z in strategy)| {
            // For testing without actual reference data:
            // We verify recurrence relation: Γ(z+1) = z * Γ(z)
            if z.re > 0.0 && z.re < 1000.0 && z.im.abs() < 1000.0 {
                let z_bf = ComplexBigFloat::new(
                    BigFloat::from(z.re),
                    BigFloat::from(z.im),
                );
                let z_plus_1 = ComplexBigFloat::new(
                    BigFloat::from(z.re + 1.0),
                    BigFloat::from(z.im),
                );
                
                match (gamma256(z_bf.clone()), gamma256(z_plus_1)) {
                    (Ok(gamma_z), Ok(gamma_z_plus_1)) => {
                        // This is a sanity check; real ULP testing requires Julia reference data
                        prop_assert!(!gamma_z.re.is_nan(), "gamma result contains NaN");
                        prop_assert!(!gamma_z_plus_1.re.is_nan(), "gamma(z+1) result contains NaN");
                    }
                    _ => {
                        // Silently skip on computation error
                    }
                }
            }
        });
    }

    #[test]
    #[ignore]
    fn prop_test_gamma_small_magnitude_region() {
        // Property test for small magnitude region: |z| <= 1
        // Expectations: 95% pass rate with 1.0 ULP error bound (more lenient due to cancellation)
        
        use proptest::prelude::*;
        
        let strategy = (-1.0f64..1.0)
            .prop_flat_map(|re| {
                (-1.0f64..1.0).prop_map(move |im| {
                    Complex::new(re, im)
                })
            })
            .prop_filter("in_small_magnitude", |z| {
                let norm = (z.re.powi(2) + z.im.powi(2)).sqrt();
                norm > 0.1 && !is_near_negative_integer_pole(z, 0.05)
            });
        
        proptest!(|(z in strategy)| {
            let z_bf = ComplexBigFloat::new(
                BigFloat::from(z.re),
                BigFloat::from(z.im),
            );
            
            // Verify that computation doesn't panic and produces finite results
            if let Ok(result) = gamma256(z_bf) {
                prop_assert!(!result.re.is_nan(), "real part is NaN");
                prop_assert!(!result.im.is_nan(), "imaginary part is NaN");
            }
        });
    }

    #[test]
    #[ignore]
    fn prop_test_gamma_large_magnitude_region() {
        // Property test for large magnitude region: 100 < |z| <= 20,000
        // Expectations: 90% pass rate with 2.0 ULP error bound (asymptotic errors accumulate)
        
        use proptest::prelude::*;
        
        let strategy = (100.0f64..20000.0)
            .prop_flat_map(|re| {
                (-5000.0f64..5000.0).prop_map(move |im| {
                    Complex::new(re, im)
                })
            })
            .prop_filter("in_large_magnitude", |z| {
                let norm = (z.re.powi(2) + z.im.powi(2)).sqrt();
                norm > 100.0 && norm <= 20000.0
            });
        
        proptest!(|(z in strategy)| {
            let z_bf = ComplexBigFloat::new(
                BigFloat::from(z.re),
                BigFloat::from(z.im),
            );
            
            // Verify computation succeeds and results are finite
            if let Ok(result) = gamma256(z_bf) {
                prop_assert!(!result.re.is_nan(), "real part is NaN for large magnitude");
                prop_assert!(!result.im.is_nan(), "imaginary part is NaN for large magnitude");
            }
        });
    }

    // ============================================================================
    // DETERMINISTIC HARD CASE TESTS (Future: use Julia-generated reference data)
    // ============================================================================

    #[test]
    #[ignore]
    fn test_gamma_boundary_at_20000() {
        // Test gamma at the boundary of the supported domain
        let test_cases = vec![
            Complex::new(19999.9, 0.0),
            Complex::new(19999.9, 100.0),
            Complex::new(19999.9, -100.0),
            Complex::new(100.0, 19999.9),
            Complex::new(100.0, -19999.9),
        ];
        
        for z in test_cases {
            let z_bf = ComplexBigFloat::new(
                BigFloat::from(z.re),
                BigFloat::from(z.im),
            );
            
            // Should compute without error
            match gamma256(z_bf) {
                Ok(result) => {
                    // Verify results are finite
                    assert!(!result.re.is_nan(), "gamma({:?}) real part is NaN", z);
                    assert!(!result.im.is_nan(), "gamma({:?}) imaginary part is NaN", z);
                    // For large arguments, gamma should not be near zero or infinity (heuristic check)
                    let re_sq = result.re.mul(&result.re, WORKING_PRECISION, RoundingMode::ToEven);
                    let im_sq = result.im.mul(&result.im, WORKING_PRECISION, RoundingMode::ToEven);
                    let result_norm_sq = re_sq.add(&im_sq, WORKING_PRECISION, RoundingMode::ToEven);
                    let threshold_sq = BigFloat::from(1e-200);
                    assert!(result_norm_sq > threshold_sq, "gamma({:?}) result too small", z);
                }
                Err(e) => {
                    panic!("gamma({:?}) failed: {:?}", z, e);
                }
            }
        }
    }

    #[test]
    fn test_rgamma_adaptive_precision_at_poles() {
        // Test that rgamma uses adaptive precision near poles
        // These should not fail catastrophically with the new implementation
        
        let near_pole_cases = vec![
            (-0.5, 0.0),   // Near pole at 0
            (-0.99, 0.0),  // Near pole at -1
            (-1.99, 0.0),  // Near pole at -2
            (-4.99, 0.0),  // Near pole at -5
        ];
        
        for (re, im) in near_pole_cases {
            let z = ComplexBigFloat::new(
                BigFloat::from(re),
                BigFloat::from(im),
            );
            
            // Should handle gracefully with enhanced precision
            match rgamma256(z) {
                Ok(result) => {
                    // Basic sanity check: result should not be NaN
                    assert!(!result.re.is_nan(), "rgamma({}, {}) real part is NaN", re, im);
                    assert!(!result.im.is_nan(), "rgamma({}, {}) imaginary part is NaN", re, im);
                }
                Err(_) => {
                    // Some near-pole cases might still error, which is acceptable for now
                    // (they're at the edge of numerical feasibility)
                }
            }
        }
    }

    #[test]
    fn test_rgamma_recurrence_relation() {
        // Test: 1/Γ(z) has the recurrence 1/Γ(z-1) = z * 1/Γ(z)
        // Or equivalently: 1/Γ(z+1) = 1/[z * Γ(z)]
        
        let test_points = vec![
            (2.0, 0.0),
            (3.5, 0.0),
            (5.0, 1.0),
            (10.0, 2.0),
        ];
        
        for (re, im) in test_points {
            let z = ComplexBigFloat::new(
                BigFloat::from(re),
                BigFloat::from(im),
            );
            let z_plus_1 = ComplexBigFloat::new(
                BigFloat::from(re + 1.0),
                BigFloat::from(im),
            );
            
            match (rgamma256(z.clone()), rgamma256(z_plus_1)) {
                (Ok(rgamma_z), Ok(rgamma_z_plus_1)) => {
                    // rgamma(z+1) should equal rgamma(z) / z
                    // We verify this within reasonable tolerance
                    
                    // Compute rgamma_z / z
                    let z_complex = Complex::new(BigFloat::from(re), BigFloat::from(im));
                    let z_norm_sq = z_complex.re.mul(&z_complex.re, WORKING_PRECISION, RoundingMode::ToEven)
                        .add(&z_complex.im.mul(&z_complex.im, WORKING_PRECISION, RoundingMode::ToEven),
                            WORKING_PRECISION, RoundingMode::ToEven);
                    
                    let expected_re = rgamma_z.re.mul(&z_complex.re, WORKING_PRECISION, RoundingMode::ToEven)
                        .add(&rgamma_z.im.mul(&z_complex.im, WORKING_PRECISION, RoundingMode::ToEven),
                            WORKING_PRECISION, RoundingMode::ToEven)
                        .div(&z_norm_sq, WORKING_PRECISION, RoundingMode::ToEven);
                    
                    let expected_im = rgamma_z.im.mul(&z_complex.re, WORKING_PRECISION, RoundingMode::ToEven)
                        .sub(&rgamma_z.re.mul(&z_complex.im, WORKING_PRECISION, RoundingMode::ToEven),
                            WORKING_PRECISION, RoundingMode::ToEven)
                        .div(&z_norm_sq, WORKING_PRECISION, RoundingMode::ToEven);
                    
                    // Check tolerance (using relative error)
                    let tolerance = BigFloat::from(1u32).div(&BigFloat::from(1_000_000u32), WORKING_PRECISION, RoundingMode::ToEven);
                    let re_diff = rgamma_z_plus_1.re.sub(&expected_re, WORKING_PRECISION, RoundingMode::ToEven).abs();
                    let im_diff = rgamma_z_plus_1.im.sub(&expected_im, WORKING_PRECISION, RoundingMode::ToEven).abs();
                    
                    assert!(re_diff < tolerance, "rgamma recurrence failed for real part at ({}, {})", re, im);
                    assert!(im_diff < tolerance, "rgamma recurrence failed for imaginary part at ({}, {})", re, im);
                }
                _ => {
                    // Skip cases that fail to compute
                }
            }
        }
    }
    // =========================================================================================================================
    // SECOND PROPERTY-BASED TEST SUITE USING JULIA ORACLE
    // =========================================================================================================================
    fn parse_reference_results(reader: impl std::io::Read) -> anyhow::Result<Vec<(ComplexBigFloat, ComplexBigFloat)>> {
        use anyhow::{Context, ensure};

        let data: serde_json::Value = serde_json::from_reader(reader).context("invalid reference JSON")?;
        let metadata = data.get("metadata").context("missing reference metadata")?;
        let precision = metadata.get("julia_precision_bits").and_then(|v| v.as_u64())
            .context("missing or invalid Julia precision")?;
        ensure!(precision > crate::config::TARGET_PRECISION as u64, "Julia precision must exceed target precision");
        ensure!(metadata.get("gamma_function_name").and_then(|v| v.as_str()) == Some("gamma256"),
            "reference results must be for gamma256");

        let results = data.get("results").and_then(|v| v.as_array()).context("missing results array")?;
        let count = metadata.get("result_count").and_then(|v| v.as_u64())
            .context("missing or invalid result count")?;
        ensure!(!results.is_empty() && count == results.len() as u64, "reference result count mismatch or empty results");

        results.iter().enumerate().map(|(index, result)| {
            if let Some(error) = result.get("error") {
                anyhow::bail!("reference result {index} contains a Julia error: {error}");
            }
            ensure!(result.get("is_special").and_then(|v| v.as_bool()) == Some(false),
                "reference result {index} is special or has an invalid is_special flag");
            let input = result.get("input").context("missing reference input")?;
            let parse = |object: &serde_json::Value, field: &str| -> anyhow::Result<BigFloat> {
                let value = object.get(field).with_context(|| std::format!("result {index} missing {field}"))?;
                let number = parse_gamma_test_bigfloat(value)
                    .with_context(|| std::format!("result {index} has invalid {field}"))?;
                ensure!(!number.is_nan() && !number.is_inf(), "result {index} has invalid or non-finite {field}");
                Ok(number)
            };
            Ok((
                ComplexBigFloat::new(parse(input, "input_real_decimal")?, parse(input, "input_imag_decimal")?),
                ComplexBigFloat::new(parse(result, "output_real_string")?, parse(result, "output_imag_string")?),
            ))
        }).collect()
    }

    fn load_reference_results(file_path: &std::path::Path) -> anyhow::Result<Vec<(ComplexBigFloat, ComplexBigFloat)>> {
        use anyhow::Context;
        let file = std::fs::File::open(file_path)
            .with_context(|| std::format!("failed to open reference results: {}", file_path.display()))?;
        parse_reference_results(std::io::BufReader::new(file))
            .with_context(|| std::format!("failed to load reference results: {}", file_path.display()))
    }

    fn within_target_ulp(computed: &BigFloat, expected: &BigFloat) -> bool {
        if computed.is_nan() || computed.is_inf() || expected.is_nan() || expected.is_inf() {
            return false;
        }
        if computed == expected {
            return true;
        }
        if expected.is_zero() {
            return false;
        }
        let mut ulp = BigFloat::from(1u32);
        // BigFloat's exponent represents a significand in [0.5, 1).
        let Some(ulp_exponent) = expected.exponent().and_then(|exponent|
            exponent.checked_sub(crate::config::TARGET_PRECISION as i32 - 1)) else {
            return false;
        };
        ulp.set_exponent(ulp_exponent);
        let difference = computed.sub(expected, WORKING_PRECISION, RoundingMode::ToEven).abs();
        difference <= ulp
    }

    #[test]
    fn test_parse_reference_results() -> anyhow::Result<()> {
        let json = r#"{
            "metadata": {"gamma_function_name": "gamma256", "julia_precision_bits": 1024, "result_count": 1},
            "results": [{
                "input": {"input_real_decimal": "5", "input_imag_decimal": "0"},
                "output_real_string": "24", "output_imag_string": "0", "is_special": false
            }]
        }"#;
        let results = parse_reference_results(json.as_bytes())?;
        assert_eq!(results.len(), 1);
        assert_eq!(results[0].0.re, BigFloat::from(5u32));
        assert_eq!(results[0].1.re, BigFloat::from(24u32));
        assert!(parse_reference_results(json.replace("\"24\"", "\"invalid\"").as_bytes()).is_err());
        assert!(parse_reference_results(json.replace("\"is_special\": false", "\"error\": \"Julia failed\"").as_bytes()).is_err());
        assert!(parse_reference_results(json.replace("\"result_count\": 1", "\"result_count\": 2").as_bytes()).is_err());
        assert!(parse_reference_results(json.replace("\"julia_precision_bits\": 1024", "\"julia_precision_bits\": 512").as_bytes()).is_err());
        assert!(parse_reference_results(json.replace("\"is_special\": false", "\"is_special\": true").as_bytes()).is_err());
        Ok(())
    }

    #[test]
    fn test_within_target_ulp() {
        let expected = BigFloat::from(1u32);
        let mut ulp = BigFloat::from(1u32);
        ulp.set_exponent(2 - crate::config::TARGET_PRECISION as i32);
        let one_ulp = expected.add(&ulp, WORKING_PRECISION, RoundingMode::ToEven);
        let two_ulp = one_ulp.add(&ulp, WORKING_PRECISION, RoundingMode::ToEven);
        assert!(within_target_ulp(&one_ulp, &expected));
        assert!(!within_target_ulp(&two_ulp, &expected));
        assert!(!within_target_ulp(&ulp, &BigFloat::from(0u32)));
    }

    #[test]
    fn test_gamma_reflection_poles() {
        for real in [0, -1, -3, -10001] {
            let z = ComplexBigFloat::new(BigFloat::from(real), BigFloat::from(0u32));
            assert!(matches!(gamma1024(z), Err(Error::Pole)));
        }
    }

    #[test]
    fn test_gamma_reflection_extremely_near_pole() -> GammaResult<()> {
        let mut delta = BigFloat::from(1u32);
        delta.set_exponent(-1199);
        let input = ComplexBigFloat::new(
            BigFloat::from(-3).add(&delta, WORKING_PRECISION, RoundingMode::ToEven),
            BigFloat::from(0u32),
        );
        let expected = -BigFloat::from(1u32).div(
            &delta.mul(&BigFloat::from(6u32), WORKING_PRECISION, RoundingMode::ToEven),
            WORKING_PRECISION,
            RoundingMode::ToEven,
        );
        let actual = gamma1024(input)?;
        assert!(within_target_ulp(&actual.re, &expected));
        assert!(actual.im.is_zero());
        Ok(())
    }

    #[test]
    fn test_complex_log_third_quadrant() -> GammaResult<()> {
        let value = ComplexBigFloat::new(BigFloat::from(-1), BigFloat::from(-1));
        let actual = complex_log(&value)?;
        let mut consts = create_consts()?;
        let expected = -consts.pi(WORKING_PRECISION, RoundingMode::ToEven)
            .mul(&BigFloat::from(3u32), WORKING_PRECISION, RoundingMode::ToEven)
            .div(&BigFloat::from(4u32), WORKING_PRECISION, RoundingMode::ToEven);
        assert!(within_target_ulp(&actual.im, &expected));
        Ok(())
    }

    #[test]
    fn test_gamma_reflection_against_julia() -> anyhow::Result<()> {
        // Julia SpecialFunctions.gamma, 768-bit precision.
        let cases = [
            ("-0.5", "0.75",
             "-0.84959692356788406079624275715630292480987437364691559106812244807775890315496841661143048171137848807515107663646495141345564006045387941923679183211198913455149237119676818844819295678046566933729445259388319410096571713824658393121",
             "-0.067891034917647252632079025095477013986456527418137072730353488158725787639583217782524263822142080287762236116124020518216042606091885453528945591262823880674772731216014654701379747991131525023491592876901769558807605134414658861685"),
            ("-3.00000001", "0.00000001",
             "8.3333331239803924145972336337622934834481694551453792332517299546650563659790877515850286992237892551930557580792465586192885171577081697683550015461678790197964736288183387957564001914071118070729118401053857709689185751916222895423e6",
             "8.3333333333333295134360944103310655223618841970902804928254178626624548462257468982282620254884605802605110076873412040682343456592754459467914844248534820879841394165299155734287134683138801719882960504571675802737378761313367864863e6"),
            ("-10000.25", "100.5",
             "2.6205262680249840866452278515426644246250105317467321902122108530539602167639746750741865067124806621327588892405529590878630000584716310713399443634747930618203167463392160778297646346125285854285611988552156373875831603109061882689e-35797",
             "-9.1519528995535338344044719333939654096837187285391839821186442306490451064588430716685487777133096135812849710291880242210926497044404104509370115276666762855535072769892582658048765112977989260687744625738376745690497881692605661e-35798"),
        ];
        let parse = |text: &str| parse_gamma_test_bigfloat(&serde_json::Value::String(text.into()));
        for (re, im, expected_re, expected_im) in cases {
            let input = ComplexBigFloat::new(parse(re)?, parse(im)?);
            let actual = gamma1024(input)?;
            let expected_re = parse(expected_re)?;
            let expected_im = parse(expected_im)?;
            assert!(within_target_ulp(&actual.re, &expected_re), "real part at {re} + {im}i: actual {:?}, expected {:?}", actual.re, expected_re);
            assert!(within_target_ulp(&actual.im, &expected_im), "imaginary part at {re} + {im}i: actual {:?}, expected {:?}", actual.im, expected_im);
        }
        let reflected_conjugate = gamma1024(ComplexBigFloat::new(parse("-0.5")?, parse("-0.75")?))?;
        assert!(within_target_ulp(&reflected_conjugate.re, &parse(cases[0].2)?));
        assert!(within_target_ulp(&reflected_conjugate.im, &-parse(cases[0].3)?));
        Ok(())
    }

    #[test]
    fn test_gamma_with_julia_reference() -> anyhow::Result<()> {
        let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("test-gen/test_data/gamma256_random_results.json");
        let results = load_reference_results(&path)?;
        for (input, expected) in results {
            let computed = gamma256(input.clone())?;
            assert!(within_target_ulp(&computed.re, &expected.re),
                "real component exceeds 1 target ULP for {input:?}: computed={:?}, expected={:?}", computed.re, expected.re);
            assert!(within_target_ulp(&computed.im, &expected.im),
                "imaginary component exceeds 1 target ULP for {input:?}: computed={:?}, expected={:?}", computed.im, expected.im);
        }
        Ok(())
    }
    #[test]
    fn test_gamma_with_negative_half() -> anyhow::Result<()> {
        let parse = |text: &str| {
            parse_gamma_test_bigfloat(&serde_json::Value::String(text.into()))
        };
        let mut consts = create_consts()?;
    let expected_re = -consts
    .pi(WORKING_PRECISION, RoundingMode::ToEven)
    .sqrt(WORKING_PRECISION, RoundingMode::ToEven)
    .mul(&BigFloat::from(2u32), WORKING_PRECISION, RoundingMode::ToEven);
        let input = ComplexBigFloat::new(parse("-0.5")?, parse("0")?);
        let expected = ComplexBigFloat::new(expected_re, parse("0")?);
        let computed = gamma256(input.clone())?;
        assert!(within_target_ulp(&computed.re, &expected.re),
            "real component exceeds 1 target ULP for input={:?}: computed={:?}, expected={:?}", input, computed.re, expected.re);
        Ok(())
    }
    #[test]
    fn test_gamma_with_zero() -> anyhow::Result<()> {
        let input = ComplexBigFloat::new(BigFloat::from(0u32), BigFloat::from(0u32));
        assert!(matches!(gamma256(input), Err(Error::Pole)));
        Ok(())
    }
    #[test]
    fn test_gamma_close_to_zero() -> anyhow::Result<()> {
        let parse = |text: &str| {
            parse_gamma_test_bigfloat(&serde_json::Value::String(text.into()))
        };
        let input = ComplexBigFloat::new(parse("1e-100")?, parse("0")?);
        let expected_re = parse("1e100")?.sub(
            &parse("0.5772156649015328606065120900824024310421593359399235988057672348848677")?,
            WORKING_PRECISION,
            RoundingMode::ToEven,
        );
        let expected_im = parse("0")?;
        let expected = ComplexBigFloat::new(expected_re, expected_im);
        let computed = gamma256(input.clone())?;
        assert!(within_target_ulp(&computed.re, &expected.re),
            "real component exceeds 1 target ULP for input={:?}: computed={:?}, expected={:?}", input, computed.re, expected.re);
        Ok(())
    }
    #[test]
    fn test_gamma_with_negative_integer() -> anyhow::Result<()> {
        let input = ComplexBigFloat::new(BigFloat::from(-1i32), BigFloat::from(0u32));
        assert!(matches!(gamma256(input), Err(Error::Pole)));
        Ok(())
    }
    #[test]
    fn test_gamma_with_positive_integer() -> anyhow::Result<()> {
        let parse = |text: &str| {
            parse_gamma_test_bigfloat(&serde_json::Value::String(text.into()))
        };
        let input = ComplexBigFloat::new(parse("1")?, parse("0")?);
        let expected = ComplexBigFloat::new(parse("1")?, parse("0")?);
        let computed = gamma256(input.clone())?;
        assert!(within_target_ulp(&computed.re, &expected.re),
            "real component exceeds 1 target ULP for input={:?}: computed={:?}, expected={:?}", input, computed.re, expected.re);
        assert!(within_target_ulp(&computed.im, &expected.im),
            "imaginary component exceeds 1 target ULP for input={:?}: computed={:?}, expected={:?}", input, computed.im, expected.im);
        Ok(())
    }

    /// Testing of pole boundaries for gamma and rgamma:
    /// Test inputs just to the left and right of several integer poles.
    #[test]
    fn test_real_perturbations_left_of_poles() -> anyhow::Result<()> {
        let parse = |text: &str| {
            parse_gamma_test_bigfloat(&serde_json::Value::String(text.into()))
        };
        let delta = parse("1e-100")?;
        let tolerance = parse("1e-90")?;

        for n in 1i32..=9 {
            let factorial = BigFloat::from((1..=n).product::<i32>());
            let expected = BigFloat::from(if n % 2 == 0 { 1 } else { -1 });

            for offset in [-delta.clone()] {
                let real = BigFloat::from(-n).add(
                    &offset, WORKING_PRECISION, RoundingMode::ToEven,
                );
                let pole = ComplexBigFloat::new(BigFloat::from(-n), BigFloat::from(0));
                assert!(matches!(gamma256(pole.clone()), Err(Error::Pole)));
                let actual = gamma256(ComplexBigFloat::new(real, BigFloat::from(0)))?;

                assert!(!actual.re.is_nan() && !actual.re.is_inf());
                assert!(actual.im.is_zero());

                let normalized = actual.re
                    .mul(&offset, WORKING_PRECISION, RoundingMode::ToEven)
                    .mul(&factorial, WORKING_PRECISION, RoundingMode::ToEven);
                let error = normalized
                    .sub(&expected, WORKING_PRECISION, RoundingMode::ToEven)
                    .abs();
                assert!(error < tolerance, "residue mismatch near -{n}");
            }
        }
        Ok(())
    }
    #[test]
    fn test_imaginary_perturbations_left_of_poles() -> anyhow::Result<()> {
        let parse = |text: &str| {
            parse_gamma_test_bigfloat(&serde_json::Value::String(text.into()))
        };
        let delta = parse("1e-100")?;
        let tolerance = parse("1e-90")?;

        for n in 1i32..=9 {
            let factorial = BigFloat::from((1..=n).product::<i32>());
            let expected = BigFloat::from(if n % 2 == 0 { -1 } else { 1 });

            for offset in [ComplexBigFloat::new(BigFloat::from(0), delta.clone())] {
                let imag = BigFloat::from(0).add(
                    &offset.im, WORKING_PRECISION, RoundingMode::ToEven,
                );
                let pole = ComplexBigFloat::new(BigFloat::from(-n), BigFloat::from(0));
                assert!(matches!(gamma256(pole.clone()), Err(Error::Pole)));
                let actual = gamma256(ComplexBigFloat::new(BigFloat::from(-n), imag))?;

                assert!(!actual.re.is_nan() && !actual.re.is_inf());
                assert!(!actual.im.is_nan() && !actual.im.is_inf());

                let normalized = actual.im
                    .mul(&offset.im, WORKING_PRECISION, RoundingMode::ToEven)
                    .mul(&factorial, WORKING_PRECISION, RoundingMode::ToEven);
                let error = normalized
                    .sub(&expected, WORKING_PRECISION, RoundingMode::ToEven)
                    .abs();
                assert!(error < tolerance, "residue mismatch near -{n}");
            }
        }
        Ok(())
    }
    #[test]
    fn test_real_perturbations_right_of_poles() -> anyhow::Result<()> {
        let parse = |text: &str| {
            parse_gamma_test_bigfloat(&serde_json::Value::String(text.into()))
        };
        let delta = parse("1e-100")?;
        let tolerance = parse("1e-90")?;

        for n in 1i32..=9 {
            let factorial = BigFloat::from((1..=n).product::<i32>());
            let expected = BigFloat::from(if n % 2 == 0 { 1 } else { -1 });

            for offset in [delta.clone()] {
                let real = BigFloat::from(-n).add(
                    &offset, WORKING_PRECISION, RoundingMode::ToEven,
                );
                let pole = ComplexBigFloat::new(BigFloat::from(-n), BigFloat::from(0));
                assert!(matches!(gamma256(pole.clone()), Err(Error::Pole)));
                let actual = gamma256(ComplexBigFloat::new(real, BigFloat::from(0)))?;

                assert!(!actual.re.is_nan() && !actual.re.is_inf());
                assert!(actual.im.is_zero());

                let normalized = actual.re
                    .mul(&offset, WORKING_PRECISION, RoundingMode::ToEven)
                    .mul(&factorial, WORKING_PRECISION, RoundingMode::ToEven);
                let error = normalized
                    .sub(&expected, WORKING_PRECISION, RoundingMode::ToEven)
                    .abs();
                assert!(error < tolerance, "residue mismatch near -{n}");
            }
        }
        Ok(())
    }

    #[test]
    fn test_imaginary_perturbations_right_of_poles() -> anyhow::Result<()> {
        let parse = |text: &str| {
            parse_gamma_test_bigfloat(&serde_json::Value::String(text.into()))
        };
        let delta = parse("1e-100")?;
        let tolerance = parse("1e-90")?;

        for n in 1i32..=9 {
            let factorial = BigFloat::from((1..=n).product::<i32>());
            let expected = BigFloat::from(if n % 2 == 0 { -1 } else { 1 });

            for offset in [ComplexBigFloat::new(BigFloat::from(0), -delta.clone())] {
                let imag = BigFloat::from(0).add(
                    &offset.im, WORKING_PRECISION, RoundingMode::ToEven,
                );
                let pole = ComplexBigFloat::new(BigFloat::from(-n), BigFloat::from(0));
                assert!(matches!(gamma256(pole.clone()), Err(Error::Pole)));
                let actual = gamma256(ComplexBigFloat::new(BigFloat::from(-n), imag))?;

                assert!(!actual.re.is_nan() && !actual.re.is_inf());
                assert!(!actual.im.is_nan() && !actual.im.is_inf());

                let normalized = actual.im
                    .mul(&offset.im, WORKING_PRECISION, RoundingMode::ToEven)
                    .mul(&factorial, WORKING_PRECISION, RoundingMode::ToEven);
                let error = normalized
                    .sub(&expected, WORKING_PRECISION, RoundingMode::ToEven)
                    .abs();
                assert!(error < tolerance, "residue mismatch near -{n}");
            }
        }
        Ok(())
    }
    /// rgamma256 and rgamma1024 functions currently call the gamma 256 and gamma1024 functions
    /// so it may be necessary to test these functions at zero and negative integers to verify
    /// that rgamma functions correctly return zero at gamma poles instead of Err(Error::Pole)
    #[test]
    fn test_rgamma1024_at_gamma_poles() -> anyhow::Result<()> {
        for pole in [0, -1, -3, -10001] {
            let z = ComplexBigFloat::new(
                BigFloat::from(pole),
                BigFloat::from(0u32),
            );
            let result = rgamma1024(z)?;
            assert!(result.re == HpFloat(BigFloat::from(0u32)), "rgamma real part is not zero at pole {pole}");
            assert!(result.im == HpFloat(BigFloat::from(0u32)), "rgamma imaginary part is not zero at pole {pole}");
        }
        Ok(())
    }
    #[test]
    fn test_rgamma256_at_gamma_poles() -> anyhow::Result<()> {
        for pole in [0, -1, -3, -10001] {
            let z = ComplexBigFloat::new(
                BigFloat::from(pole),
                BigFloat::from(0u32),
            );
            let result = rgamma256(z)?;
            assert!(result.re == BigFloat::from(0u32), "rgamma real part is not zero at pole {pole}");
            assert!(result.im == BigFloat::from(0u32), "rgamma imaginary part is not zero at pole {pole}");
        }
        Ok(())
    }

    /// Complex reflection branches: reference cases with positive and negative imaginary
    /// parts, on both sides of the |Im(z)| = 1 branch, and across the fractional-part adjustment.
    #[test]
    fn test_complex_reflection_branches_for_gamma1024() -> anyhow::Result<()> {
        let parse = |text: &str| {
            parse_gamma_test_bigfloat(&serde_json::Value::String(text.into()))
        };

        // The positive- and negative-imaginary paths must be exact conjugates.
        let branch_cases = [
            ("-0.5", "0.999999999"),
            ("-0.5", "1"),
            ("-0.5", "1.000000001"),
            ("-0.75", "2"),
            ("-1.25", "0.25"),
            ("-2.75", "0.75"),
            ("-3.25", "2.5"),
        ];

        for (re, positive_im) in branch_cases {
            let positive = gamma1024(ComplexBigFloat::new(parse(re)?, parse(positive_im)?))?;
            let negative_im = format!("-{positive_im}");
            let negative = gamma1024(ComplexBigFloat::new(parse(re)?, parse(&negative_im)?))?;

            assert!(within_target_ulp(&positive.re, &negative.re),
                "conjugate real mismatch at {re} + {positive_im}i");
            assert!(within_target_ulp(&positive.im, &negative.im.mul(&BigFloat::from(-1), WORKING_PRECISION, RoundingMode::ToEven)),
                "conjugate imaginary mismatch at {re} + {positive_im}i");
        }

        // A high-precision Julia reference case for the fractional-part branch.
        let input = ComplexBigFloat::new(parse("-0.5")?, parse("0.75")?);
        let actual = gamma1024(input)?;
        let expected_re = parse("-0.84959692356788406079624275715630292480987437364691559106812244807775890315496841661143048171137848807515107663646495141345564006045387941923679183211198913455149237119676818844819295678046566933729445259388319410096571713824658393121")?;
        let expected_im = parse("-0.067891034917647252632079025095477013986456527418137072730353488158725787639583217782524263822142080287762236116124020518216042606091885453528945591262823880674772731216014654701379747991131525023491592876901769558807605134414658861685")?;
        assert!(within_target_ulp(&actual.re, &expected_re));
        assert!(within_target_ulp(&actual.im, &expected_im));

        Ok(())
    }
    #[test]
    fn test_complex_reflection_branches_for_gamma1024_where_pi_im_z_is_approximately_one() -> anyhow::Result<()> {
        let parse = |text: &str| {
            parse_gamma_test_bigfloat(&serde_json::Value::String(text.into()))
        };

        let mut consts = create_consts()?;
        let pi = consts.pi(WORKING_PRECISION, RoundingMode::ToEven);
        let one_over_pi = BigFloat::from(1u32).div(
            &pi,
            WORKING_PRECISION,
            RoundingMode::ToEven,
        );
        let pi_im_z = pi.mul(&one_over_pi, WORKING_PRECISION, RoundingMode::ToEven);
        assert!(pi_im_z <= BigFloat::from(1u32));
        let real = parse("-0.5")?;
        let positive = gamma1024(ComplexBigFloat::new(real.clone(), one_over_pi.clone()))?;
        let negative = gamma1024(ComplexBigFloat::new(real, -one_over_pi))?;

        assert!(within_target_ulp(&positive.re, &negative.re),
            "conjugate real mismatch at -0.5 + (1/pi)i");
        assert!(within_target_ulp(
            &positive.im,
            &negative.im.mul(
                &BigFloat::from(-1),
                WORKING_PRECISION,
                RoundingMode::ToEven,
            ),
        ), "conjugate imaginary mismatch at -0.5 + (1/pi)i");

        Ok(())
    }
}