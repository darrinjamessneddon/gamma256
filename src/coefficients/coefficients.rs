extern crate alloc;
use alloc::borrow::Cow;
use alloc::vec::Vec;
use astro_float::{BigFloat, RoundingMode};

use crate::config::{WORKING_PRECISION, create_context, create_consts};
use crate::error::{Error, GammaResult, MathError};

pub fn factorial(n: u64) -> GammaResult<BigFloat> {
    let mut result = BigFloat::from(1u64);
    for i in 2..=n {
        result = result
            .mul(&BigFloat::from(i), 256, RoundingMode::ToEven);
    }
    Ok(result)
}

pub const SPOUGE_A: usize = 390;

#[cfg(feature = "std")]
pub(crate) fn gamma_spouge_coefficients() -> GammaResult<Cow<'static, [BigFloat]>> {
    use std::sync::OnceLock;

    static COEFFICIENTS: OnceLock<GammaResult<Vec<BigFloat>>> = OnceLock::new();
    COEFFICIENTS
        .get_or_init(|| spouge_coefficients(SPOUGE_A))
        .as_ref()
        .map(|coefficients| Cow::Borrowed(coefficients.as_slice()))
        .map_err(Clone::clone)
}

#[cfg(not(feature = "std"))]
pub(crate) fn gamma_spouge_coefficients() -> GammaResult<Cow<'static, [BigFloat]>> {
    spouge_coefficients(SPOUGE_A).map(Cow::Owned)
}

pub fn spouge_coefficients(a: usize) -> GammaResult<Vec<BigFloat>> {
    if !(2..451).contains(&a) {
        return Err(Error::Math(MathError::new(
            "Spouge parameter must be between 2 and 250",
        )));
    }

    let _ctx = create_context()?;
    let mut consts = create_consts()?;
    let tau = BigFloat::from(2u32).mul(
        &consts.pi(WORKING_PRECISION, RoundingMode::ToEven),
        WORKING_PRECISION,
        RoundingMode::ToEven,
    );
    // Compute sqrt(2*pi) as exp(log(2*pi)/2).
    let tau_log = tau.ln(WORKING_PRECISION, RoundingMode::ToEven, &mut consts);
    let tau_log_half = tau_log.mul(
        &BigFloat::from(0.5),
        WORKING_PRECISION,
        RoundingMode::ToEven,
    );
    let tau_sqrt = tau_log_half.exp(WORKING_PRECISION, RoundingMode::ToEven, &mut consts);

    let mut factorial = BigFloat::from(1u32);
    let coefficients = (0..a)
        .map(|k| {
            if k == 0 {
                return tau_sqrt.clone();
            }

            if k > 1 {
                factorial = factorial.mul(
                    &BigFloat::from((k - 1) as u32),
                    WORKING_PRECISION,
                    RoundingMode::ToEven,
                );
            }
            let sign = if k % 2 == 0 {
                -BigFloat::from(1u32)
            } else {
                BigFloat::from(1u32)
            };
            let k_big = BigFloat::from(k as u32);
            let a_minus_k = BigFloat::from(a as u32).sub(
                &k_big,
                WORKING_PRECISION,
                RoundingMode::ToEven,
            );
            let k_minus_half = k_big.sub(
                &BigFloat::from(0.5),
                WORKING_PRECISION,
                RoundingMode::ToEven,
            );
            let a_minus_k_log =
                a_minus_k.ln(WORKING_PRECISION, RoundingMode::ToEven, &mut consts);
            let pow_exponent = a_minus_k_log.mul(
                &k_minus_half,
                WORKING_PRECISION,
                RoundingMode::ToEven,
            );
            let pow_term =
                pow_exponent.exp(WORKING_PRECISION, RoundingMode::ToEven, &mut consts);
            let exp_term =
                a_minus_k.exp(WORKING_PRECISION, RoundingMode::ToEven, &mut consts);
            let product = pow_term.mul(&exp_term, WORKING_PRECISION, RoundingMode::ToEven);
            let numerator = sign.mul(&product, WORKING_PRECISION, RoundingMode::ToEven);
            numerator.div(&factorial, WORKING_PRECISION, RoundingMode::ToEven)
        })
        .collect::<Vec<_>>();
    Ok(coefficients)
}

#[cfg(all(test, feature = "std"))]
mod tests {
    use super::*;

    #[test]
    fn gamma_coefficients_are_shared_across_threads() -> GammaResult<()> {
        let barrier = std::sync::Barrier::new(4);
        std::thread::scope(|scope| {
            let handles: Vec<_> = (0..4).map(|_| {
                let barrier = &barrier;
                scope.spawn(move || -> GammaResult<usize> {
                    barrier.wait();
                    let coefficients = gamma_spouge_coefficients()?;
                    assert!(matches!(coefficients, Cow::Borrowed(_)));
                    assert_eq!(coefficients.len(), SPOUGE_A);
                    Ok(coefficients.as_ptr() as usize)
                })
            }).collect();
            let addresses: Vec<_> = handles.into_iter()
                .map(|handle| handle.join().unwrap())
                .collect::<GammaResult<_>>()?;
            assert!(addresses.iter().all(|address| *address == addresses[0]));
            Ok::<(), Error>(())
        })?;
        let coefficients = gamma_spouge_coefficients()?;
        assert_eq!(coefficients.as_ref(), spouge_coefficients(SPOUGE_A)?.as_slice());
        Ok(())
    }
}