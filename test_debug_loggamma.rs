use gamma256::primitives::primitives::ComplexBigFloat;
use gamma256::config::WORKING_PRECISION;
use gamma256::gamma::gamma::loggamma;
use astro_float::{BigFloat, RoundingMode};

fn main() {
    // Create complex number 0.5 + 0i
    let z = ComplexBigFloat {
        re: BigFloat::from_f64(0.5, WORKING_PRECISION),
        im: BigFloat::from(0u32),
    };
    
    match loggamma(z) {
        Ok(result) => {
            println!("Result real part:");
            println!("{:?}", result.re);
            println!("\nExpected: 0.5723649429247");
            
            // Convert to f64 for easier reading
            let result_f64 = result.re.to_f64();
            println!("As f64: {}", result_f64);
        }
        Err(e) => {
            println!("Error: {:?}", e);
        }
    }
}
