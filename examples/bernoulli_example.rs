/// Example: Computing Bernoulli numbers for Euler-Maclaurin formula
///
/// This example demonstrates how to use the Bernoulli numbers API
/// to compute coefficients for the Euler-Maclaurin formula, which is
/// essential for computing polygamma functions.

use gamma256::coefficients::{
    calculate_bernoulli_numbers,
    get_bernoulli_number,
};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    println!("=== Bernoulli Numbers Example ===\n");

    // Example 1: Calculate a batch of Bernoulli numbers
    println!("1. Batch calculation of first 10 Bernoulli numbers:");
    println!("   calculate_bernoulli_numbers(10)\n");
    
    let bernoullis = calculate_bernoulli_numbers(10)?;
    
    for b in &bernoullis {
        println!("   B_{:2} = {}/{}", 
                 b.index, 
                 b.value.numer(), 
                 b.value.denom());
    }
    println!();

    // Example 2: Get individual Bernoulli numbers
    println!("2. Individual lookups:");
    for n in 0..6 {
        let bn = get_bernoulli_number(n)?;
        println!("   B_{} = {}/{}", n, bn.numer(), bn.denom());
    }
    println!();

    // Example 3: Understand the convention
    println!("3. Convention check:");
    println!("   - B_0 = 1 (always 1)");
    println!("   - B_1 = -1/2 (standard convention)");
    println!("   - B_n = 0 for odd n > 1 (by convention)");
    println!("   - B_2n ≠ 0 for even indices");
    
    for n in 1..10 {
        let bn = get_bernoulli_number(n)?;
        if bn.numer() == &0.into() {
            println!("   B_{} = 0 ✓", n);
        }
    }
    println!();

    // Example 4: Use in Euler-Maclaurin formula context
    println!("4. Euler-Maclaurin formula usage:");
    println!("   For polygamma computation, use coefficients:");
    println!("   ψ(z) ≈ log(z) - 1/(2z) - Σ(k=1 to p) B_(2k)/(2k*z^(2k))");
    println!();
    println!("   The Bernoulli numbers B_2, B_4, B_6, ... are:");
    
    for k in 1..6 {
        let b_2k = get_bernoulli_number(2 * k)?;
        println!("   B_{:2} = {}/{}", 2*k, b_2k.numer(), b_2k.denom());
    }
    println!();

    // Example 5: Performance tip - cache for reuse
    println!("5. Recommended usage pattern:");
    println!("   // Compute once at startup");
    println!("   let bernoullis = calculate_bernoulli_numbers(30)?;");
    println!("   ");
    println!("   // Store in static/global for all polygamma computations");
    println!("   static BERNOULLI_CACHE: OnceLock<Vec<_>> = OnceLock::new();");
    println!("   BERNOULLI_CACHE.get_or_init(|| bernoullis);");
    println!("   ");
    println!("   // Reuse in digamma, trigamma, etc.");
    println!("   for b_2k in BERNOULLI_CACHE.get().unwrap().iter().step_by(2) {{");
    println!("       // use b_2k.value as coefficient");
    println!("   }}");
    println!();

    // Example 6: Show that the API integrates with error handling
    println!("6. Error handling:");
    println!("   Functions return GammaResult<T> for consistency");
    println!("   with the crate's error handling pattern.");
    println!("   ");
    println!("   match calculate_bernoulli_numbers(100) {{");
    println!("       Ok(bs) => println!(\"Computed {{}} Bernoullis\", bs.len()),");
    println!("       Err(e) => eprintln!(\"Error: {{:?}}\", e),");
    println!("   }}");
    println!();

    println!("✓ All examples completed successfully!");
    Ok(())
}
