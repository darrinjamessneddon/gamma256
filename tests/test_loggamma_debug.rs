
use gamma256::primitives::primitives::ComplexBigFloat;
use gamma256::config::WORKING_PRECISION;
use gamma256::gamma::gamma::loggamma;
use astro_float::BigFloat;

#[test]
fn test_loggamma_debug() -> gamma256::error::GammaResult<()> {
    let test_values = vec![0.5, 1.0, 2.0, 3.0, 5.0];
    
    println!("\n========== DEBUG: ACTUAL LOGGAMMA VALUES ==========");
    
    for x in test_values {
        let z = ComplexBigFloat {
            re: BigFloat::from_f64(x, WORKING_PRECISION),
            im: BigFloat::from_f64(0.0, WORKING_PRECISION),
        };
        
        let result = loggamma(z)?;
        
        // Try to convert to f64 or string for display
        println!("loggamma({}) = {:?}", x, result.re);
    }
    
    Ok(())
}
