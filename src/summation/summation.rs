extern crate alloc;
use astro_float::{BigFloat, RoundingMode};

use crate::config::WORKING_PRECISION;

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
    pub fn add(&mut self, term: BigFloat) -> &mut Self {
        let sum = self
            .kahan_sum
            .add(&term, WORKING_PRECISION, RoundingMode::ToEven);
        if self.kahan_sum.abs() >= term.abs() {
            let correction = self
                .kahan_sum
                .sub(&sum, WORKING_PRECISION, RoundingMode::ToEven)
                .add(&term, WORKING_PRECISION, RoundingMode::ToEven);
            self.compensation =
                self.compensation
                    .add(&correction, WORKING_PRECISION, RoundingMode::ToEven);
        } else {
            let correction = term.sub(&sum, WORKING_PRECISION, RoundingMode::ToEven).add(
                &self.kahan_sum,
                WORKING_PRECISION,
                RoundingMode::ToEven,
            );
            self.compensation =
                self.compensation
                    .add(&correction, WORKING_PRECISION, RoundingMode::ToEven);
        }
        self.kahan_sum = sum;
        self
    }
}
