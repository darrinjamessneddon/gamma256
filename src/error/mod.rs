extern crate alloc;

use alloc::string::String;
use core::fmt::{Display, Formatter};

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct MathError(pub String);

impl MathError {
    pub fn new(message: impl Into<String>) -> Self {
        MathError(message.into())
    }
}

impl Display for MathError {
    fn fmt(&self, formatter: &mut Formatter<'_>) -> core::fmt::Result {
        formatter.write_str(&self.0)
    }
}

impl core::error::Error for MathError {}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ParseError;

impl Display for ParseError {
    fn fmt(&self, formatter: &mut Formatter<'_>) -> core::fmt::Result {
        formatter.write_str("parse error")
    }
}

impl core::error::Error for ParseError {}

#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Error {
    Math(MathError),
    Parse(ParseError),
    Pole,
    NotANumber,
    ConversionError(String),
}

impl Display for Error {
    fn fmt(&self, formatter: &mut Formatter<'_>) -> core::fmt::Result {
        match self {
            Self::Math(error) => Display::fmt(error, formatter),
            Self::Parse(error) => Display::fmt(error, formatter),
            Self::Pole => formatter.write_str("function has a pole at this point"),
            Self::NotANumber => formatter.write_str("not a number"),
            Self::ConversionError(msg) => formatter.write_str(msg),
        }
    }
}

impl core::error::Error for Error {}

pub type GammaResult<T> = Result<T, Error>;
