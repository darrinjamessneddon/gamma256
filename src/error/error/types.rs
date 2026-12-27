/// The purpose of this crate is to define and handle errors in a consistent manner to minimize
/// panic situations and to provide meaningful error messages.
/// This module provides a general error type and utilities for error handling.
extern crate alloc;
extern crate core;
extern crate thiserror;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ParseError {
    InvalidFormat,
    UnexpectedCharacter,
}

impl core::fmt::Display for ParseError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            ParseError::InvalidFormat => write!(f, "Invalid format"),
            ParseError::UnexpectedCharacter => write!(f, "Unexpected character"),
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MathError {
    ParameterOutOfRange,
    Pole,
    DivisionByZero,
    NotANumber,
    Overflow,
    Underflow,
}

impl core::fmt::Display for MathError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            MathError::ParameterOutOfRange => write!(f, "Parameter out of range"),
            MathError::Pole => write!(f, "Pole"),
            MathError::DivisionByZero => write!(f, "Division by zero"),
            MathError::Overflow => write!(f, "Overflow"),
            MathError::Underflow => write!(f, "Underflow"),
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Error {
    Parse(ParseError),
    Math(MathError),
}

impl core::fmt::Display for Error {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            Error::Parse(e) => write!(f, "Parse error: {}", e),
            Error::Math(e) => write!(f, "Math error: {}", e),
        }
    }
}

impl From<ParseError> for Error {
    fn from(err: ParseError) -> Self {
        Error::Parse(err)
    }
}

impl From<MathError> for Error {
    fn from(err: MathError) -> Self {
        Error::Math(err)
    }
}

pub type Result<T> = core::result::Result<T, Error>;

pub type GammaResult<T> = Result<T>;
