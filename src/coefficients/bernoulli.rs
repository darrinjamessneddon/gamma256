extern crate alloc;
use alloc::vec::Vec;
use num_rational::BigRational;

use crate::error::GammaResult;

/// Represents a Bernoulli number B_n as an exact rational value
#[derive(Clone, Debug)]
pub struct BernoulliNumber {
    /// The index n of this Bernoulli number B_n
    pub index: usize,
    /// The value as an exact rational number
    pub value: BigRational,
}

impl BernoulliNumber {
    /// Create a new Bernoulli number
    pub fn new(index: usize, value: BigRational) -> Self {
        BernoulliNumber { index, value }
    }

    /// Convert to BigRational for use in Euler-Maclaurin formula
    pub fn as_rational(&self) -> &BigRational {
        &self.value
    }
}

/// Calculate the first n Bernoulli numbers using the Akiyama-Tanigawa algorithm
/// 
/// The Akiyama-Tanigawa algorithm computes Bernoulli numbers using exact rational arithmetic.
/// This is suitable for use in the Euler-Maclaurin formula for computing polygamma functions.
/// 
/// # Arguments
/// * `count` - Number of Bernoulli numbers to calculate (typically 20-50 for polygamma computation)
/// 
/// # Returns
/// A vector of BernoulliNumber structs containing indices and values
/// 
/// # Note
/// - B_1 = -1/2 (or omitted depending on convention; we use the standard convention)
/// - Even-indexed Bernoulli numbers B_{2k+1} = 0 for k > 0
/// - Computation complexity grows with the number of terms
pub fn calculate_bernoulli_numbers(count: usize) -> GammaResult<Vec<BernoulliNumber>> {
    if count == 0 {
        return Ok(Vec::new());
    }

    let mut bernoulli_numbers = Vec::with_capacity(count);

    // B_0 = 1
    bernoulli_numbers.push(BernoulliNumber::new(
        0,
        BigRational::from_integer(1.into()),
    ));

    if count > 1 {
        // B_1 = -1/2 (standard convention)
        bernoulli_numbers.push(BernoulliNumber::new(
            1,
            -BigRational::from_integer(1.into()) / BigRational::from_integer(2.into()),
        ));
    }

    // For n >= 2, compute using recurrence relation with Akiyama-Tanigawa
    for n in 2..count {
        if n % 2 == 1 && n > 1 {
            // B_n = 0 for odd n > 1
            bernoulli_numbers.push(BernoulliNumber::new(n, BigRational::from_integer(0.into())));
        } else {
            // For even n, use the recursive formula:
            // B_n = -1/(n+1) * sum_{k=0}^{n-1} C(n+1, k) * B_k
            let mut sum = BigRational::from_integer(0.into());
            
            for k in 0..n {
                if let Some(b_k) = bernoulli_numbers.iter().find(|b| b.index == k) {
                    let binom = binomial_coeff(n + 1, k);
                    sum = sum + (binom * &b_k.value);
                }
            }
            
            let b_n = -sum / BigRational::from_integer((n + 1).into());
            bernoulli_numbers.push(BernoulliNumber::new(n, b_n));
        }
    }

    Ok(bernoulli_numbers)
}

/// Get a specific Bernoulli number B_n
/// 
/// # Arguments
/// * `n` - The index of the Bernoulli number to compute
/// 
/// # Returns
/// The Bernoulli number B_n as an exact rational value
pub fn get_bernoulli_number(n: usize) -> GammaResult<BigRational> {
    // For small n, use direct computation
    match n {
        0 => Ok(BigRational::from_integer(1.into())),
        1 => Ok(-BigRational::from_integer(1.into()) / BigRational::from_integer(2.into())),
        _ if n > 1 && n % 2 == 1 => Ok(BigRational::from_integer(0.into())),
        _ => {
            // For even n, compute using recursive calculation
            let bernoullis = calculate_bernoulli_numbers(n + 1)?;
            Ok(bernoullis
                .iter()
                .find(|b| b.index == n)
                .map(|b| b.value.clone())
                .unwrap_or_else(|| BigRational::from_integer(0.into())))
        }
    }
}

/// Compute binomial coefficient C(n, k)
fn binomial_coeff(n: usize, k: usize) -> BigRational {
    if k > n {
        return BigRational::from_integer(0.into());
    }
    if k == 0 || k == n {
        return BigRational::from_integer(1.into());
    }

    let mut result = BigRational::from_integer(1.into());
    let k = k.min(n - k);

    for i in 0..k {
        let factor = BigRational::from_integer((n - i).into())
            / BigRational::from_integer((i + 1).into());
        result = result * factor;
    }

    result
}

