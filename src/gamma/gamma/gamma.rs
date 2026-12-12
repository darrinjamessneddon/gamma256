extern crate alloc;
use astro_float::{BigFloat, RoundingMode};

pub fn factorial(n: u64) -> BigFloat {
    let mut result = BigFloat::from(1u64);
    for i in 2..=n {
        result = result
            .mul(&BigFloat::from(i), 256, RoundingMode::ToEven);
    }
    result
}

pub fn spouge_coefficients(a: u64) -> BigFloat {
    if !(2..200).contains(&a) {
        panic!("Parameter 'a' must be in the range 2..200");
    } else {
        factorial(a)
    }
}

/// Add structs and functions for Kahan summation
#[derive(Debug, Clone)]
pub struct Kahan {
    pub kahan_sum: BigFloat,
    pub compensation: BigFloat,
}

impl Kahan {
    /// Creates a compensated accumulator with the provided running sum and compensation
    pub fn new(kahan_sum: BigFloat, compensation: BigFloat) -> Self {
        Self {
            kahan_sum,
            compensation,
        }
    }

    /// Code to feed a new term into the accumulator using Neumaier's algorithm
    pub fn add(&mut self, term: BigFloat) -> Self {
        let sum = self.kahan_sum + term;
        if self.kahan_sum.abs() >= term.abs() {
            self.compensation += (elf.kahan_sum) - sum + term;
        } else {
            self.compensation += (term - sum) + self.kahan_sum;
        }
        self.kahan_sum = sum;
        *self
    }
}


pub fn gamma256() {
    // code implementation here

}
