#![cfg_attr(not(any(test, feature = "std")), no_std)]

#[macro_use]
pub mod logging;

pub mod config;
pub mod primitives;
pub mod bigfloat_to_f256;
pub mod coefficients;
pub mod summation;
pub mod gamma;
pub mod error;
pub mod polygamma_functions;

pub mod gamma256 {
    /// This is a rust library to compute the family of gamma functions in a no-std environment.
    /// The strategy employed is to compute these functions using astro-float for high-precision arithmetic.
    /// It supports computations in a no-std environment by relying on the alloc crate for dynamic memory allocation.
    /// It is designed to provide accurate results for a wide range of input values.
    /// It aims to be a reliable tool for mathematical computations involving gamma functions.
    /// The first step in building this library is to create a module containing the wrappers, structs and functions necessary
    /// to provide inputs for the submodules that will perform the gamma function computations.
    /// This module will serve as the foundation for the functions housed in other modules of the library.
    /// It will define the necessary data structures and functions to facilitate the computation of gamma functions.
    /// This includes defining input types, result types, and any auxiliary functions required for the computation.
    /// It will also handle any necessary conversions and validations to ensure the correctness of the inputs.
    /// Additionally, it will provide a clear and consistent interface for other modules to interact with the family of gamma
    /// functions in a consistent manner.
    /// 
    extern crate alloc;

    // The following submodules will be defined to organize the library's functionality:
    // - 'primitives': This submodule will contain the data structures and types necessary for representing inputs and results
    // including input types, wrappers, complex number structs, and result types.
    // - 'summation": This submodule will contain the kahan summation algorithm.
    // - 'coefficients:' This submodule will contain the precomputed coefficients used in the Spouge approximation for the gamma function and
    // the bernoulli numbers used in the  Euler-Maclaurin formula for the computation of the polygamma functions.
    // - 'gamma': This submodule will contain the implementations of the gamma function, the reciprocal gamma function and the log-gamma function
    // using the Spouge approximation with (a= 180)
    // -'polygamma': This submodule will contain the implementation of the digamma, trigamma, tetragamma and pentagamma functions
    // -'error': This submodule will contain the definitions and handling of errors that may occur during the handling of primitives, or of
    // computations involving the gamma and polygamma functions.

    pub use crate::primitives;
    pub use crate::summation;
    pub use crate::coefficients;
    pub use crate::gamma;
    pub use crate::error::Error;
    pub use crate::polygamma_functions;

    
}

