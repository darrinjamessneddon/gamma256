use astro_float::{ctx::Context, Consts, RoundingMode};
use crate::error::{Error, GammaResult, MathError};

pub const TARGET_PRECISION: usize = 512;
pub const WORKING_PRECISION: usize = TARGET_PRECISION + 1536; // Total 2048 bits
pub const GUARD_DIGITS: usize = 1536; // Number of guard digits add to the target precision

pub fn create_context() -> GammaResult<Context> {
    let consts = Consts::new()
        .map_err(|_| Error::Math(MathError::new("Failed to create constants")))?;
    
    Ok(Context::new(
        WORKING_PRECISION,
        RoundingMode::ToEven,
        consts,
        -(GUARD_DIGITS as i32),
        GUARD_DIGITS as i32,
    ))
}

pub fn create_consts() -> GammaResult<Consts> {
    Consts::new()
        .map_err(|_| Error::Math(MathError::new("Failed to create constants")))
}

