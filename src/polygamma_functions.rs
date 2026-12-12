//! This module provides an implementation of the digamma, trigamma, tetragamma, pentagamma and polygamma functions.

extern crate alloc;

pub mod polygamma_functions {
    extern crate alloc;

    use crate::primitives::ComplexBigFloat;
    use crate::primitives::Complex256f;
    use crate::primitives::bigfloat_from_f256;
    use crate::error::{Error, GammaResult};
    use alloc::string::ToString;
    use astro_float::RoundingMode;
    use crate::config::WORKING_PRECISION;
    use astro_float::BigFloat;

    /// Compute π with high precision
    fn compute_pi() -> BigFloat {
        // Use Machin's formula: π/4 = 4*arctan(1/5) - arctan(1/239)
        // For now, use Chudnovsky algorithm approximation via BigFloat operations
        let mut consts = astro_float::Consts::new().expect("Failed to create constants");
        consts.pi(WORKING_PRECISION, RoundingMode::ToEven)
    }

    /// Compute sin(z) for ComplexBigFloat: sin(x+iy) = sin(x)cosh(y) + i*cos(x)sinh(y)
    fn sin_complex(z: &ComplexBigFloat) -> ComplexBigFloat {
        let mut consts = astro_float::Consts::new().expect("Failed to create constants");
        let sin_x = z.re.sin(WORKING_PRECISION, RoundingMode::ToEven, &mut consts);
        let cos_x = z.re.cos(WORKING_PRECISION, RoundingMode::ToEven, &mut consts);
        let sinh_y = z.im.sinh(WORKING_PRECISION, RoundingMode::ToEven, &mut consts);
        let cosh_y = z.im.cosh(WORKING_PRECISION, RoundingMode::ToEven, &mut consts);
        
        ComplexBigFloat {
            re: sin_x.mul(&cosh_y, WORKING_PRECISION, RoundingMode::ToEven),
            im: cos_x.mul(&sinh_y, WORKING_PRECISION, RoundingMode::ToEven),
        }
    }

    /// Compute cos(z) for ComplexBigFloat: cos(x+iy) = cos(x)cosh(y) - i*sin(x)sinh(y)
    fn cos_complex(z: &ComplexBigFloat) -> ComplexBigFloat {
        let mut consts = astro_float::Consts::new().expect("Failed to create constants");
        let sin_x = z.re.sin(WORKING_PRECISION, RoundingMode::ToEven, &mut consts);
        let cos_x = z.re.cos(WORKING_PRECISION, RoundingMode::ToEven, &mut consts);
        let sinh_y = z.im.sinh(WORKING_PRECISION, RoundingMode::ToEven, &mut consts);
        let cosh_y = z.im.cosh(WORKING_PRECISION, RoundingMode::ToEven, &mut consts);
        
        ComplexBigFloat {
            re: cos_x.mul(&cosh_y, WORKING_PRECISION, RoundingMode::ToEven),
            im: {
                let neg_sin_sinh = sin_x.mul(&sinh_y, WORKING_PRECISION, RoundingMode::ToEven).neg();
                neg_sin_sinh
            }
        }
    }

    /// Compute cot(z) = cos(z)/sin(z) for ComplexBigFloat
    fn cot_complex(z: &ComplexBigFloat) -> ComplexBigFloat {
        let sin_z = sin_complex(z);
        let cos_z = cos_complex(z);
        cos_z / sin_z
    }

    fn bernoulli_numbers(n: i32) -> ComplexBigFloat {
        let n = n as usize;
        let mut values = alloc::vec![ComplexBigFloat::from(0); n + 1];
        for m in 0..=n {
            values[m] = ComplexBigFloat::one() / ComplexBigFloat::from((m + 1) as i32);
            for j in (1..=m).rev() {
                let difference = values[j - 1].clone() - values[j].clone();
                values[j - 1] = ComplexBigFloat::from(j as i32) * difference;
            }
        }
        values[0].clone()
    }

    // Function to compute the digamma function for ComplexBigFloat numbers with 1024-bit precision
    // using the Euler-Maclaurin formula for asymptotic expansion and reflection formula for Re(z) ≤ 0.5
    // Inputs:
    // -z: ComplexBigFloat number for which to compute the digamma function
    // Returns:
    // - GammaResult containing the computed digamma function value for the input z
    // - if there is an error during the computation GammaResult will contain the error
    // For a function f(t) where f(t) where f(t) → 0 as t → ♾️, the Euler-Maclaurin formula can be used to 
    // approximate the sum of f(t) over a range by using the formula:
    // 𝚺 f(t) = ∫ f(t) dt + 1/2 f(t) + 𝚺 B2k / (2k)! f^(2k-1) + R (remainder term)
    // where B2k are the Bernoulli numbers and R is the remainder term
    pub fn digamma1024(z: ComplexBigFloat) -> GammaResult<ComplexBigFloat> {
        // The digamma function has a pole at zero and non-positive integers.
        if z.re <= BigFloat::from_u32(0, WORKING_PRECISION)
            && z.im.is_zero()
            && z.re.fract().is_zero()
        {
            return Err(Error::Pole);
        }
        // For Re(z) < 0.5, use reflection formula: Ψ(z) = Ψ(1-z) - π*cot(πz)
        // For Re(z) ≥ 0.5, proceed with recurrence and asymptotic expansion
        let half = BigFloat::from_u32(1, WORKING_PRECISION).div(
            &BigFloat::from_u32(2, WORKING_PRECISION),
            WORKING_PRECISION,
            RoundingMode::ToEven,
        );
        
        if z.re < half {
            let one = ComplexBigFloat::one();
            let one_minus_z = one.clone() - z.clone();
            
            // Recursively compute Ψ(1-z)
            // Note: 1-z will have Re(1-z) = 1 - Re(z) > 0.5 when Re(z) < 0.5
            let psi_reflected = digamma1024(one_minus_z)?;
            
            // Compute π*cot(πz)
            let pi = compute_pi();
            let pi_z = ComplexBigFloat {
                re: pi.clone().mul(&z.re, WORKING_PRECISION, RoundingMode::ToEven),
                im: pi.mul(&z.im, WORKING_PRECISION, RoundingMode::ToEven),
            };
            
            let cot_pi_z = cot_complex(&pi_z);
            let pi_cot = ComplexBigFloat {
                re: pi.clone().mul(&cot_pi_z.re, WORKING_PRECISION, RoundingMode::ToEven),
                im: pi.mul(&cot_pi_z.im, WORKING_PRECISION, RoundingMode::ToEven),
            };
            
            return Ok(psi_reflected - pi_cot);
        }

        // Calculate magnitude: sqrt(re^2 + im^2)
        let re_sq = z.re.mul(&z.re, WORKING_PRECISION, RoundingMode::ToEven);
        let im_sq = z.im.mul(&z.im, WORKING_PRECISION, RoundingMode::ToEven);
        let magnitude_sq = re_sq.add(&im_sq, WORKING_PRECISION, RoundingMode::ToEven);
        let magnitude = magnitude_sq.sqrt(WORKING_PRECISION, RoundingMode::ToEven);
        // Shift the argument if its magnitude is less than 20
        let mut z = z;
        let twenty = astro_float::BigFloat::from_u32(20, WORKING_PRECISION);
        if magnitude < twenty {
            // Calculate Ψ(z) = Ψ(z + 1) - 1/z
            let one_over_z = ComplexBigFloat::one() / z.clone();
            z = z + ComplexBigFloat::one();
            let digamma_z_plus_one = digamma1024(z);
            return Ok(digamma_z_plus_one? - one_over_z);
        }
        // Now magnitude is at least 20, proceed with asymptotic expansion
        let ln_z = ComplexBigFloat {
            re: magnitude,
            im: z.im.clone(),
        };
        let one = ComplexBigFloat::one();
        let one_over_z = one.clone() / z.clone();
        let half_one_over_z = one_over_z / ComplexBigFloat::from(2);
        let prefactor = ln_z - half_one_over_z;
        // Next compute the summation loop
        let n = 100;
        let mut sum = ComplexBigFloat::from(0);
        for k in 1..= n + 1 {
            // Compute the numerator term {B2_k}
            let bernoulli = bernoulli_numbers(2 * k);
            let mut z_pow = ComplexBigFloat::one();
            for _ in 0..(2 * k) {
                z_pow = z_pow * z.clone();
            }
            let z_pow_times_2_k = z_pow * ComplexBigFloat::from(2 * k);
            let term = bernoulli / z_pow_times_2_k;
            sum = sum + term;
        }
        
        // Any required argument shifts were handled recursively above.
        Ok(prefactor + sum)
    }

    // Function to take a complex number with f256 real and imaginary parts and compute its digamma function value
    pub fn digamma256(z: ComplexBigFloat) -> GammaResult<ComplexBigFloat> {
        digamma1024(z)
    }
    
    // Function to take a Complex256f number and compute its digamma function value
    pub fn digamma256_f256(z: Complex256f) -> GammaResult<Complex256f> {
        // Convert f256 → BigFloat for computation
        use crate::primitives::{bigfloat_from_f256, bigfloat_to_f256};
        let z_big = ComplexBigFloat {
            re: bigfloat_from_f256(z.re, WORKING_PRECISION, RoundingMode::ToEven)?,
            im: bigfloat_from_f256(z.im, WORKING_PRECISION, RoundingMode::ToEven)?,
        };
        let result = digamma1024(z_big)?;
        Ok(Complex256f {
            re: bigfloat_to_f256(&result.re)
                .map_err(|e| Error::ConversionError(alloc::format!("failed to convert digamma real part to f256: {e}")))?,
            im: bigfloat_to_f256(&result.im)
                .map_err(|e| Error::ConversionError(alloc::format!("failed to convert digamma imaginary part to f256: {e}")))?,
        })
    }

    // Function to compute the trigamma function for ComplexBigFloat numbers with 1024-bit precision
    // The trigamma function is the second derivative of the logarithm of the gamma function (ψ'(z)).
    // It is calculated using the Euler-Maclaurin formula for asymptotic expansion.
    // The asymptotic expansion is used for large |z| to improve convergence and accuracy.
    // For smaller |z|, the recurrence relation is used to shift the argument into the asymptotic region.
    pub fn trigamma1024(z: ComplexBigFloat) -> GammaResult<ComplexBigFloat> {
        // The trigamma function has double poles (poles of order 2) at non-positive integers.
        // and thus has no residues.
        if z.re <= BigFloat::from_u32(0, WORKING_PRECISION)
            && z.im.is_zero()
            && z.re.fract().is_zero()
        {
            return Err(Error::Pole);
        }
        // For Re(z) < 0.5, use the reflection formula to shift the argument into the region when Re(z) >= 0.5.
        // For Re(z) >= 0.5, proceed with the recurrence and asymptotic expansion.
        let half = astro_float::BigFloat::from_u32(1, WORKING_PRECISION).div(
            &astro_float::BigFloat::from_u32(2, WORKING_PRECISION), WORKING_PRECISION, RoundingMode::ToEven
        );
        if z.re < half {
            // Ψ'(z) = π² csc²(πz) - Ψ"(1-z).
            let one_minus_z = ComplexBigFloat::one() - z.clone();
            let psi_prime_reflected = trigamma1024(one_minus_z)?;

            let pi = compute_pi();
            let pi_z = ComplexBigFloat {
                re: pi.clone().mul(&z.re, WORKING_PRECISION, RoundingMode::ToEven),
                im: pi.mul(&z.im, WORKING_PRECISION, RoundingMode::ToEven),
            };
            let sin_pi_z = sin_complex(&pi_z);
            let sin_squared = sin_pi_z.clone() * sin_pi_z;
            let pi = compute_pi();
            let pi_squared = pi.clone().mul(&pi, WORKING_PRECISION, RoundingMode::ToEven);
            let pi_squared_complex = ComplexBigFloat {
                re: pi_squared,
                im: BigFloat::from_u32(0, WORKING_PRECISION),
            };
            return Ok(pi_squared_complex / sin_squared - psi_prime_reflected);
        }
        
        // Use Ψ'(z) = Ψ'(z + 1) + 1/z² until the asymptotic region is reached.
        let re_sq = z.re.mul(&z.re, WORKING_PRECISION, RoundingMode::ToEven);
        let im_sq = z.im.mul(&z.im, WORKING_PRECISION, RoundingMode::ToEven);
        let magnitude_sq = re_sq.add(&im_sq, WORKING_PRECISION, RoundingMode::ToEven);
        let magnitude = magnitude_sq.sqrt(WORKING_PRECISION, RoundingMode::ToEven);
        let twenty = astro_float::BigFloat::from_u32(20, WORKING_PRECISION);
        if magnitude < twenty {
            let one_over_z = ComplexBigFloat::one() / z.clone();
            let shifted = trigamma1024(z + ComplexBigFloat::one())?;
            return Ok(shifted + one_over_z.clone() * one_over_z);
        }

        // Ψ'(z) ~ 1/z + 1/(2z²) + Σ B₂ₖ/z^(2k+1).
        let one = ComplexBigFloat::one();
        let one_over_z = one.clone() / z.clone();
        let mut sum = one_over_z.clone()
            + (one_over_z.clone() * one_over_z) / ComplexBigFloat::from(2);
        for k in 1..=101 {
            let bernoulli = bernoulli_numbers(2 * k);
            let mut z_pow = ComplexBigFloat::one();
            for _ in 0..(2 * k + 1) {
                z_pow = z_pow * z.clone();
            }
            sum = sum + bernoulli / z_pow;
        }
        Ok(sum)
    }
    // Function to take a ComplexBigFloat and return its trigamma value with 256-bit precision.
    pub fn trigamma256(z: ComplexBigFloat) -> GammaResult<ComplexBigFloat> {
        trigamma1024(z)
    }

    // Function to take a Complex256f number and return its trigamma value with 256-bit precision.
    pub fn trigamma256_256f(z: Complex256f) -> GammaResult<Complex256f> {
        // Convert Complex256f to ComplexBigFloat
        use crate::primitives::bigfloat_to_f256;
        let z_big = ComplexBigFloat {
            re: bigfloat_from_f256(z.re, WORKING_PRECISION, RoundingMode::ToEven)?,
            im: bigfloat_from_f256(z.im, WORKING_PRECISION, RoundingMode::ToEven)?,
        };
        let result = trigamma1024(z_big)?;
        // Convert the result back to Complex256f
        Ok(Complex256f {
            re: bigfloat_to_f256(&result.re)
                .map_err(|_| Error::ConversionError(alloc::string::String::from("failed to convert re to f256")))?,
            im: bigfloat_to_f256(&result.im)
                .map_err(|_| Error::ConversionError(alloc::string::String::from("failed to convert im to f256")))?,
        })
    }

// Function to compute tetragamma (Ψ"): the third derivative of the logarithm of the gamma function
// Inputs:
// - z: ComplexBigFloat number for which to compute the tetragamma function
// Returns:
// - GammaResult containing the computed tetragamma function value
// The tetragamma function has poles at zero and non-positive integers.
// For Re(z) < 0.5, the reflection formula is used to shift into the region Re(z) >= 0.5.
// For larger |z|, the asymptotic expansion is used for improved accuracy.
pub fn tetragamma1024(z: ComplexBigFloat) -> GammaResult<ComplexBigFloat> {
    // The tetragamma function has poles at zero and non-positive integers.
    let zero = BigFloat::from_u32(0, WORKING_PRECISION);
    if z.re <= zero.clone() && z.im.is_zero() && z.re.fract() == zero {
        return Err(Error::Pole);
    }

    // For Re(z) < 0.5, use differentiation of the trigamma reflection formula:
    // Ψ"(z) = π³ d[d?] - Ψ"(1-z)
    // Ψ"(z) = Ψ"(1-z) - 2π³ csc²(πz) cot(πz).
    // For Re(z) >= 0.5, use the standard recurrence and large-|z| algorithm
    let half = BigFloat::from_u32(1, WORKING_PRECISION).div(
        &BigFloat::from_u32(2, WORKING_PRECISION),
        WORKING_PRECISION,
        RoundingMode::ToEven,
    );
    if z.re < half {
        let one_minus_z = ComplexBigFloat::one() - z.clone();
        let reflected = tetragamma1024(one_minus_z)?;

        let pi = compute_pi();
        let pi_z = ComplexBigFloat {
            re: pi.clone().mul(&z.re, WORKING_PRECISION, RoundingMode::ToEven),
            im: pi.mul(&z.im, WORKING_PRECISION, RoundingMode::ToEven),
        };
        let sin_pi_z = sin_complex(&pi_z);
        let csc_squared = ComplexBigFloat::one() / (sin_pi_z.clone() * sin_pi_z);
        let cot_pi_z = cot_complex(&pi_z);
        let pi_squared = pi.clone().mul(&pi, WORKING_PRECISION, RoundingMode::ToEven);
        let pi_cubed = pi_squared.mul(&pi, WORKING_PRECISION, RoundingMode::ToEven);
        let scale = pi_cubed.mul(&BigFloat::from_u32(2, WORKING_PRECISION), WORKING_PRECISION, RoundingMode::ToEven);
        let factor = csc_squared * cot_pi_z;
        let correction = ComplexBigFloat {
            re: scale.mul(&factor.re, WORKING_PRECISION, RoundingMode::ToEven),
            im: scale.mul(&factor.im, WORKING_PRECISION, RoundingMode::ToEven),
        };
        return Ok(reflected - correction);
    }

    let re_sq = z.re.mul(&z.re, WORKING_PRECISION, RoundingMode::ToEven);
    let im_sq = z.im.mul(&z.im, WORKING_PRECISION, RoundingMode::ToEven);
    let magnitude_sq = re_sq.add(&im_sq, WORKING_PRECISION, RoundingMode::ToEven);
    let magnitude = magnitude_sq.sqrt(WORKING_PRECISION, RoundingMode::ToEven);
    let twenty = BigFloat::from_u32(20, WORKING_PRECISION);

    // Ψ"(z) = Ψ"(z + 1) - 2/z³.
    if magnitude < twenty {
        let z_cubed = z.clone() * z.clone() * z.clone();
        let term = ComplexBigFloat::from(2) / z_cubed;
        return Ok(tetragamma1024(z + ComplexBigFloat::one())? - term);
    }

    // Differentiate the large-|z| expansion of trigamma:
    // Ψ"(z) = 1/z + 1/(2z²) + Σ B₂ₖ/z^(2k+1).
    let one = ComplexBigFloat::one();
    let one_over_z = one.clone() / z.clone();
    let mut sum = ComplexBigFloat::from(0)
        - one_over_z.clone() * one_over_z.clone()
        - one_over_z.clone() * one_over_z.clone() * one_over_z.clone();

    for k in 1..=101 {
        let bernoulli = bernoulli_numbers(2 * k);
        let mut z_pow = ComplexBigFloat::one();
        for _ in 0..(2 * k + 2) {
            z_pow = z_pow * z.clone();
        }
        let coefficient = ComplexBigFloat::from((2 * k + 1) as i32);
        sum = sum - coefficient * bernoulli / z_pow;
    }
    Ok(sum)
}

pub fn tetragamma256(z: ComplexBigFloat) -> GammaResult<ComplexBigFloat> {
    tetragamma1024(z)
}

pub fn tetragamma256_256f(z: Complex256f) -> GammaResult<Complex256f> {
    use crate::primitives::bigfloat_to_f256;
    let z_big = ComplexBigFloat {
        re: bigfloat_from_f256(z.re, WORKING_PRECISION, RoundingMode::ToEven)?,
        im: bigfloat_from_f256(z.im, WORKING_PRECISION, RoundingMode::ToEven)?,
    };
    let result = tetragamma1024(z_big)?;
    Ok(Complex256f {
        re: bigfloat_to_f256(&result.re)
            .map_err(|_| Error::ConversionError(alloc::string::String::from("failed to convert re to f256")))?,
        im: bigfloat_to_f256(&result.im)
            .map_err(|_| Error::ConversionError(alloc::string::String::from("failed to convert im to f256")))?,
    })
}

// Function to compute pentagamma (ψ⁽⁴⁾): the fourth derivative of the logarithm of the gamma function
// Inputs:
// - z: ComplexBigFloat number for which to compute the pentagamma function
// Returns:
// - GammaResult containing the computed pentagamma function value
// The pentagamma function has poles at zero and the non-positive integers.
// For Re(z) < 0.5, the reflection formula is used to shift into the region Re(z) >= 0.5.
// For larger |z|, the asymptotic expansion is used for improved accuracy.
pub fn pentagamma1024(z: ComplexBigFloat) -> GammaResult<ComplexBigFloat> {
    if z.re <= BigFloat::from_u32(0, WORKING_PRECISION)
        && z.im.is_zero()
        && z.re.fract().is_zero()
    {
        return Err(Error::Pole);
    }
    // Use the reflection formula if z is less than 0.5
    // If Re(z) > 0.5, use the standard recurrence and large-|z| algorithm
    let half = BigFloat::from_u32(1, WORKING_PRECISION).div(
        &BigFloat::from_u32(2, WORKING_PRECISION),
        WORKING_PRECISION,
        RoundingMode::ToEven,
    );
    if z.re < half {
        let one = ComplexBigFloat::one();
        let reflected = pentagamma1024(one.clone() - z.clone())?;
        let pi = compute_pi();
        let pi_z = ComplexBigFloat {
            re: pi.clone().mul(&z.re, WORKING_PRECISION, RoundingMode::ToEven),
            im: pi.clone().mul(&z.im, WORKING_PRECISION, RoundingMode::ToEven),
        };
        let cot_pi_z = cot_complex(&pi_z);
        let sin_pi_z = sin_complex(&pi_z);
        let csc_squared = one.clone() / (sin_pi_z.clone() * sin_pi_z);
        let cot_squared = cot_pi_z.clone() * cot_pi_z.clone();
        let derivative = ComplexBigFloat::from(8)
            * cot_pi_z
            * csc_squared
            * (ComplexBigFloat::from(2) + ComplexBigFloat::from(3) * cot_squared);
        let pi_complex = ComplexBigFloat {
            re: pi,
            im: BigFloat::from_u32(0, WORKING_PRECISION),
        };
        let pi_squared = pi_complex.clone() * pi_complex.clone();
        let pi_fifth = pi_squared.clone() * pi_squared * pi_complex;
        return Ok(reflected - pi_fifth * derivative);
    }

    let re_sq = z.re.mul(&z.re, WORKING_PRECISION, RoundingMode::ToEven);
    let im_sq = z.im.mul(&z.im, WORKING_PRECISION, RoundingMode::ToEven);
    let magnitude_sq = re_sq.add(&im_sq, WORKING_PRECISION, RoundingMode::ToEven);
    let magnitude = magnitude_sq.sqrt(WORKING_PRECISION, RoundingMode::ToEven);
    let twenty = BigFloat::from_u32(20, WORKING_PRECISION);

    // ψ⁽⁴⁾(z) = ψ⁽⁴⁾(z + 1) + 24/z⁵.
    if magnitude < twenty {
        let z_squared = z.clone() * z.clone();
        let z_fifth = z_squared.clone() * z_squared * z.clone();
        let term = ComplexBigFloat::from(24) / z_fifth;
        return Ok(pentagamma1024(z + ComplexBigFloat::one())? + term);
    }

    // Differentiating the trigamma asymptotic expansion three times gives
    // ψ⁽⁴⁾(z) = -6/z⁴ - 12/z⁵ - Σ (2k+1)(2k+2)(2k+3) B₂ₖ/z^(2k+4).
    let one = ComplexBigFloat::one();
    let one_over_z = one.clone() / z.clone();
    let one_over_z_squared = one_over_z.clone() * one_over_z.clone();
    let mut sum = ComplexBigFloat::from(0)
        - ComplexBigFloat::from(6) * one_over_z_squared.clone()
            * one_over_z_squared.clone()
        - ComplexBigFloat::from(12) * one_over_z_squared
            * one_over_z.clone() * one_over_z.clone() * one_over_z.clone();

    for k in 1..=101 {
        let bernoulli = bernoulli_numbers(2 * k);
        let mut z_pow = ComplexBigFloat::one();
        for _ in 0..(2 * k + 4) {
            z_pow = z_pow * z.clone();
        }
        let coefficient = ComplexBigFloat::from(
            ((2 * k + 1) * (2 * k + 2) * (2 * k + 3)) as i32,
        );
        sum = sum - coefficient * bernoulli / z_pow;
    }
    Ok(sum)
}

pub fn pentagamma256(z: ComplexBigFloat) -> GammaResult<ComplexBigFloat> {
    pentagamma1024(z)
}

pub fn pentagamma256_256f(z: Complex256f) -> GammaResult<Complex256f> {
    use crate::primitives::bigfloat_to_f256;
    let z_big = ComplexBigFloat {
        re: bigfloat_from_f256(z.re, WORKING_PRECISION, RoundingMode::ToEven)?,
        im: bigfloat_from_f256(z.im, WORKING_PRECISION, RoundingMode::ToEven)?,
    };
    let result = pentagamma1024(z_big)?;
    Ok(Complex256f {
        re: bigfloat_to_f256(&result.re)
            .map_err(|_| Error::ConversionError("failed to convert re to f256".into()))?,
        im: bigfloat_to_f256(&result.im)
            .map_err(|_| Error::ConversionError("failed to convert im to f256".into()))?,
    })
}

// The polygamma function of order m is the (m + 1)-th derivative of the logarithm of the gamma function
// For m = 0, this is the digamma function; for m = 1, the trigamma function, etc.
// Inputs:
// - m: order of the polygamma function (non-negative integer)
// - z: ComplexBigFloat number for which to compute the polygamma function
// Returns:
// - GammaResult containing the computed polygamma function value
pub fn polygamma1024(m: u32, z: ComplexBigFloat) -> GammaResult<ComplexBigFloat> {
    if m <= 3 {
        match m {
            0 => digamma1024(z),
            1 => trigamma1024(z),
            2 => tetragamma1024(z),
            3 => pentagamma1024(z),
            _ => Err(Error::Pole),
        }
    } else {
        // The polygamma function of order m has poles at zero and non-positive integers
        if z.re <= BigFloat::from_u32(0, WORKING_PRECISION)
            && z.im.is_zero()
            && z.re.fract().is_zero()
        {
            return Err(Error::Pole);
        }

        // For m >= 4, use the convergent series
        // ψ⁽ᵐ⁾(z) = (-1)^(m+1) m! Σ (z+k)^(-(m+1)).
        let mut factorial = ComplexBigFloat::one();
        for factor in 2..=m {
            factorial = factorial * ComplexBigFloat::from(factor as i32);
        }

        let mut sum = ComplexBigFloat::from(0);
        for k in 0..10_000 {
            let base = z.clone() + ComplexBigFloat::from(k as i32);
            let mut power = ComplexBigFloat::one();
            for _ in 0..=m {
                power = power * base.clone();
            }
            sum = sum + ComplexBigFloat::one() / power;
        }

        let result = factorial * sum;
        if m % 2 == 0 {
            Ok(ComplexBigFloat {
                re: result.re.neg(),
                im: result.im.neg(),
            })
        } else {
            Ok(result)
        }
    }
}

/// Function to take a ComplexBigFloat and return its polygamma value with 256-bit precision.
pub fn polygamma256(m: u32, z: ComplexBigFloat) -> GammaResult<ComplexBigFloat> {
    polygamma1024(m, z)
}

/// Function to take a Complex256f number and return its polygamma value with 256-bit precision.
pub fn polygamma256_256f(m: u32, z: Complex256f) -> GammaResult<Complex256f> {
    use crate::primitives::bigfloat_to_f256;
    let z_big = ComplexBigFloat {
        re: bigfloat_from_f256(z.re, WORKING_PRECISION, RoundingMode::ToEven)?,
        im: bigfloat_from_f256(z.im, WORKING_PRECISION, RoundingMode::ToEven)?,
    };
    let result = polygamma1024(m, z_big)?;
    Ok(Complex256f {
        re: bigfloat_to_f256(&result.re)
            .map_err(|_| Error::ConversionError("failed to convert re to f256".to_string()))?,
        im: bigfloat_to_f256(&result.im)
            .map_err(|_| Error::ConversionError("failed to convert im to f256".to_string()))?,
    })
}
}



