extern crate alloc;
use alloc::{format, string::String};
use astro_float::{BigFloat, Consts, RoundingMode};
use f256::f256;
use core::ops::{Add, Div, Mul, Neg, Rem, Sub};
use num_complex::Complex;
use num_traits::{Num, One, Zero};
use crate::error::{Error, GammaResult, MathError};


/// Constants for BigFloats
const PREC: usize = 1024;
const RM: RoundingMode = RoundingMode::ToEven;


/// Function to map bigfloat values to f256 with error handling.
pub fn bigfloat_from_f256(val: f256, prec: usize, rm: RoundingMode) -> GammaResult<BigFloat> {
    let s = format!("{}", val);
    let mut consts = Consts::new()
        .map_err(|_| Error::Math(MathError::new("Failed to create constants")))?;
    Ok(BigFloat::parse(&s, astro_float::Radix::Dec, prec, rm, &mut consts))
}

/// Struct to wrap BigFloats
#[derive(Clone, Debug, PartialEq, PartialOrd)]
pub struct HpFloat(pub BigFloat);

/// Type alias for ergonomic high-precision complex numbers
pub type HpComplex = Complex<HpFloat>;

impl HpFloat {
    pub fn from_f32(v: f32) -> Self {
        Self(BigFloat::from_f32(v, PREC))
    }
    pub fn from_f64(v: f64) -> Self {
        Self(BigFloat::from_f64(v, PREC))
    }
    pub fn from_f256(v: f256) -> GammaResult<Self> {
        Ok(Self(bigfloat_from_f256(v, PREC, RM)?))
    }
}

/// core-ops traits for HpFloats (BigFloats wrapper)
impl Add for HpFloat {
    type Output = Self;
    fn add(self, rhs: Self) -> Self {
        Self(self.0.add(&rhs.0, PREC, RM))
    }
}

impl Sub for HpFloat {
    type Output = Self;
    fn sub(self, rhs: Self) -> Self {
        Self(self.0.sub(&rhs.0, PREC, RM))
    }
}

impl Mul for HpFloat {
    type Output = Self;
    fn mul(self, rhs: Self) -> Self {
        Self(self.0.mul(&rhs.0, PREC, RM))
    }
}
impl Div for HpFloat {
    type Output = Self;
    fn div(self, rhs: Self) -> Self {
        Self(self.0.div(&rhs.0, PREC, RM))
    }
}

impl Neg for HpFloat {
    type Output = Self;
    fn neg(self) -> Self {
        Self(self.0.neg())
    }
}

impl Rem for HpFloat {
    type Output = Self;
    fn rem(self, rhs: Self) -> Self {
        Self(self.0.rem(&rhs.0))
    }
}

/// Core num-trait identities for HpFloat
impl Zero for HpFloat {
    fn zero() -> Self {
        Self(BigFloat::from_u32(0, PREC))
    }
    fn is_zero(&self) -> bool {
        self.0.is_zero()
    }
}

impl One for HpFloat {
    fn one() -> Self {
        Self(BigFloat::from_u32(1, PREC))
    }
}

impl Num for HpFloat {
    type FromStrRadixErr = astro_float::Error;
    fn from_str_radix(str: &str, radix: u32) -> Result<Self, Self::FromStrRadixErr> {
        let r = match radix {
            2 => astro_float::Radix::Bin,
            8 => astro_float::Radix::Oct,
            10 => astro_float::Radix::Dec,
            16 => astro_float::Radix::Hex,
            _ => return Err(astro_float::Error::InvalidArgument),
        };
        let mut consts = Consts::new()?;
        Ok(Self(BigFloat::parse(str, r, PREC, RM, &mut consts)))
    }
}

// Create a generic float type so that complex numbers with real and imaginary parts
// that are either f64 or f256 can be mapped to this generic complex type.
// This allows for any type of floating point number to be mapped to HpFloat-based
// complex type as well, enabling greater flexibility in numerical computations
// of special functions and high-precision arithmetic.

/// Enum to define generic float types.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum FloatType {
    F32,
    F64,
    F256,
    HpFloat,
}
impl FloatType {
    pub fn precision(&self) -> u32 {
        match self {
            FloatType::F32 => 24,
            FloatType::F64 => 53,
            FloatType::F256 => 237,
            FloatType::HpFloat => PREC as u32,
        }
    }
    pub fn radix(&self) -> astro_float::Radix {
        match self {
            FloatType::F32 => astro_float::Radix::Bin,
            FloatType::F64 => astro_float::Radix::Bin,
            FloatType::F256 => astro_float::Radix::Bin,
            FloatType::HpFloat => astro_float::Radix::Dec,
        }
    }
    pub fn rounding_mode(&self) -> astro_float::RoundingMode {
        match self {
            FloatType::F64 => astro_float::RoundingMode::ToEven,
            FloatType::F256 => astro_float::RoundingMode::ToEven,
            FloatType::HpFloat => astro_float::RoundingMode::ToEven,
            FloatType::F32 => astro_float::RoundingMode::ToEven,
        }
    }
    pub fn exponent_bias(&self) -> i32 {
        match self {
            FloatType::F32 => 127,
            FloatType::F64 => 1023,
            FloatType::F256 => 262143,
            FloatType::HpFloat => 0,
        }
    }
    pub fn exponent_max(&self) -> i32 {
        match self {
            FloatType::F32 => 127,
            FloatType::F64 => 1023,
            FloatType::F256 => 262143,
            FloatType::HpFloat => 0,
        }
    }
    pub fn exponent_min(&self) -> i32 {
        match self {
            FloatType::F32 => -126,
            FloatType::F64 => -1022,
            FloatType::F256 => -262142,
            FloatType::HpFloat => 0,
        }
    }
    pub fn exponent_range(&self) -> i32 {
        match self {
            FloatType::F32 => 127 - (-126),
            FloatType::F64 => 1023 - (-1022),
            FloatType::F256 => 262143 - (-262142),
            FloatType::HpFloat => 0,
        }
    }
    pub fn significand_precision(&self) -> u32 {
        match self {
            FloatType::F32 => 24,
            FloatType::F64 => 53,
            FloatType::F256 => 237,
            FloatType::HpFloat => PREC as u32,
        }
    }
    pub fn significand_range(&self) -> u32 {
        match self {
            FloatType::F32 => 24,
            FloatType::F64 => 53,
            FloatType::F256 => 237,
            FloatType::HpFloat => PREC as u32,
        }
    }
    pub fn significand_max(&self) -> u32 {
        match self {
            FloatType::F32 => 24,
            FloatType::F64 => 53,
            FloatType::F256 => 237,
            FloatType::HpFloat => PREC as u32,
        }
    }
    pub fn significand_min(&self) -> u32 {
        match self {
            FloatType::F32 => 24,
            FloatType::F64 => 53,
            FloatType::F256 => 237,
            FloatType::HpFloat => PREC as u32,
        }
    }
    pub fn precision_range(&self) -> u32 {
        match self {
            FloatType::F32 => 0,
            FloatType::F64 => 0,
            FloatType::F256 => 0,
            FloatType::HpFloat => 0,
        }
    }
    pub fn precision_max(&self) -> u32 {
        match self {
            FloatType::F32 => 24,
            FloatType::F64 => 53,
            FloatType::F256 => 237,
            FloatType::HpFloat => PREC as u32,
        }
    }
    pub fn precision_min(&self) -> u32 {
        match self {
            FloatType::F32 => 24,
            FloatType::F64 => 53,
            FloatType::F256 => 237,
            FloatType::HpFloat => PREC as u32,
        }
    }
    pub fn precision_range_max(&self) -> u32 {
        match self {
            FloatType::F32 => 0,
            FloatType::F64 => 0,
            FloatType::F256 => 0,
            FloatType::HpFloat => 0,
        }
    }
    pub fn precision_range_min(&self) -> u32 {
        match self {
            FloatType::F32 => 0,
            FloatType::F64 => 0,
            FloatType::F256 => 0,
            FloatType::HpFloat => 0,
        }
    }
    pub fn mantissa_max(&self) -> u32 {
        match self {
            FloatType::F32 => 24,
            FloatType::F64 => 53,
            FloatType::F256 => 237,
            FloatType::HpFloat => PREC as u32,
        }
    }
    pub fn mantissa_min(&self) -> u32 {
        match self {
            FloatType::F32 => 24,
            FloatType::F64 => 53,
            FloatType::F256 => 237,
            FloatType::HpFloat => PREC as u32,
        }
    }
    pub fn mantissa_range(&self) -> u32 {
        match self {
            FloatType::F32 => 0,
            FloatType::F64 => 0,
            FloatType::F256 => 0,
            FloatType::HpFloat => 0,
        }
    }
    pub fn mantissa_range_max(&self) -> u32 {
        match self {
            FloatType::F32 => 0,
            FloatType::F64 => 0,
            FloatType::F256 => 0,
            FloatType::HpFloat => 0,
        }
    }
    pub fn mantissa_range_min(&self) -> u32 {
        match self {
            FloatType::F32 => 0,
            FloatType::F64 => 0,
            FloatType::F256 => 0,
            FloatType::HpFloat => 0,
        }
    }
    pub fn sign(&self) -> i32 {
        match self {
            FloatType::F32 => 1,
            FloatType::F64 => 1,
            FloatType::F256 => 1,
            FloatType::HpFloat => 1,
        }
    }
}

/// Generic type for complex numbers constructed with any of the above float types.
pub type FloatComplex = Complex<FloatType>;

impl From<&FloatType> for FloatComplex {
    fn from(val: &FloatType) -> Self {
        Complex::new(*val, *val)
    }
}

impl FloatType {
    pub fn to_complex(&self) -> FloatComplex {
        Complex::new(*self, *self)
    }
}

/// Complex number with BigFloat components for arbitrary precision arithmetic
#[derive(Debug, Clone)]
pub struct ComplexBigFloat {
    pub re: BigFloat,
    pub im: BigFloat,
}

impl ComplexBigFloat {
    pub fn new(re: BigFloat, im: BigFloat) -> Self {
        Self { re, im }
    }

    pub fn one() -> Self {
        Self {
            re: BigFloat::from_u32(1, PREC),
            im: BigFloat::from_u32(0, PREC),
        }
    }

    pub fn from(val: i32) -> Self {
        Self {
            re: BigFloat::from_u32(val as u32, PREC),
            im: BigFloat::from_u32(0, PREC),
        }
    }
}

impl Add for ComplexBigFloat {
    type Output = Self;
    fn add(self, rhs: Self) -> Self {
        Self {
            re: self.re.add(&rhs.re, PREC, RM),
            im: self.im.add(&rhs.im, PREC, RM),
        }
    }
}

impl Sub for ComplexBigFloat {
    type Output = Self;
    fn sub(self, rhs: Self) -> Self {
        Self {
            re: self.re.sub(&rhs.re, PREC, RM),
            im: self.im.sub(&rhs.im, PREC, RM),
        }
    }
}

impl Mul for ComplexBigFloat {
    type Output = Self;
    fn mul(self, rhs: Self) -> Self {
        // (a + bi) * (c + di) = (ac - bd) + (ad + bc)i
        let re = self.re.mul(&rhs.re, PREC, RM).sub(
            &self.im.mul(&rhs.im, PREC, RM),
            PREC,
            RM,
        );
        let im = self.re.mul(&rhs.im, PREC, RM).add(
            &self.im.mul(&rhs.re, PREC, RM),
            PREC,
            RM,
        );
        Self { re, im }
    }
}

impl Div for ComplexBigFloat {
    type Output = Self;
    fn div(self, rhs: Self) -> Self {
        // (a + bi) / (c + di) = ((ac + bd) + (bc - ad)i) / (c² + d²)
        let c_sq = rhs.re.mul(&rhs.re, PREC, RM);
        let d_sq = rhs.im.mul(&rhs.im, PREC, RM);
        let denom = c_sq.add(&d_sq, PREC, RM);

        let re_num = self.re.mul(&rhs.re, PREC, RM).add(
            &self.im.mul(&rhs.im, PREC, RM),
            PREC,
            RM,
        );
        let re = re_num.div(&denom, PREC, RM);

        let im_num = self.im.mul(&rhs.re, PREC, RM).sub(
            &self.re.mul(&rhs.im, PREC, RM),
            PREC,
            RM,
        );
        let im = im_num.div(&denom, PREC, RM);

        Self { re, im }
    }
}

impl Neg for ComplexBigFloat {
    type Output = Self;
    fn neg(self) -> Self {
        Self {
            re: self.re.neg(),
            im: self.im.neg(),
        }
    }
}

/// Complex number type for real and imaginary parts using the f256 crate.
pub type Complex256f = Complex<f256>;

pub trait  FormatComplex256f {
    fn fmt_complex256f(&self) -> String;
}

impl FormatComplex256f for Complex256f {
    fn fmt_complex256f(&self) -> String {
        format!("{} + {}i", fmt_component(self.re), fmt_component(self.im))
    }

}

/// Try to convert HpFloat to f256 with error propagation
/// 
/// This converts a high-precision BigFloat to f256's 237-bit significand precision.
/// Returns an error if the conversion fails (e.g., initialization error).
pub fn try_hpfloat_to_f256(val: &HpFloat) -> GammaResult<f256> {
    bigfloat_to_f256(&val.0)
        .map_err(|_| Error::Math(MathError::new("Failed to convert to f256")))
}

/// Convert HpFloat (BigFloat-based) to f256
/// 
/// This converts a high-precision BigFloat to f256's 237-bit significand precision.
/// The conversion respects f256's precision limits by parsing through string representation,
/// which allows f256's native rounding logic to handle the precision reduction properly.
/// 
/// Note: Returns NAN if conversion fails (trait constraint prevents error propagation).
/// For error handling, use `try_hpfloat_to_f256()` instead.
impl From<&HpFloat> for f256 {
    fn from(val: &HpFloat) -> Self {
        // Use the string-based conversion which respects f256's precision
        bigfloat_to_f256(&val.0).unwrap_or(f256::NAN)
    }
}

/// Function to format f256 values as a string, or in scientific notation depending on their size
/// to make these values more readable.
pub fn fmt_component(value: f256) -> String {
    let abs = value.abs();
    let large = f256::from(10_000_000.0);
    let small = f256::from(1.0) / f256::from(10_000.0);
    if abs >= large || abs <= small {
        format!("{:e}", value)
    } else {
        format!("{}", value)
    }
}

/// astro-float does not use an exponent bias, whereas IEEE 754 octuple precision f256 (binary) uses an exponent bias of 262,143
/// (2^18 -1)
/// Since BigFloat stores it exponent directly a a signed integer (i32)/Exponent), converting between BigFloat and f256 requires
/// adding or subtracting 262,143 to the exponent along with adjusting the significand accordingly.
pub fn bigfloat_to_f256(val: &BigFloat) -> Result<f256, astro_float::Error> {
    let mut consts = Consts::new()?;
    let s: String = val.format(astro_float::Radix::Dec, RM, &mut consts)?;
    s.parse::<f256>()
        .map_err(|_| astro_float::Error::InvalidArgument)

}

pub trait HpComplexExt {
    fn to_f256(&self) -> Complex256f;
}

impl HpComplexExt for HpComplex {
    fn to_f256(&self) -> Complex256f {
        Complex::new(f256::from(&self.re), f256::from(&self.im))
    }
}

pub trait FloatComplexExt {
    fn to_f32(&self) -> Complex<f32>;
    fn to_f64(&self) -> Complex<f64>;
    fn to_f256(&self) -> Complex256f;
    fn to_complex256(&self) -> Complex256f;
}
impl FloatComplexExt for FloatComplex {
    fn to_f256(&self) -> Complex256f {
        Complex::new(
            f256::from(self.re.precision() as f64),
            f256::from(self.im.precision() as f64),
        )
    }

    fn to_complex256(&self) -> Complex256f {
        self.to_f256()
    }
    
    fn to_f32(&self) -> Complex<f32> {
        Complex::new(self.re.precision() as f32, self.im.precision() as f32)
    }
    
    fn to_f64(&self) -> Complex<f64> {
        Complex::new(self.re.precision() as f64, self.im.precision() as f64)
    }
}
