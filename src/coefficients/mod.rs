#![allow(clippy::module_inception)]

pub mod bernoulli;
mod coefficients;

pub use bernoulli::{BernoulliNumber, calculate_bernoulli_numbers, get_bernoulli_number};
pub use coefficients::*;
