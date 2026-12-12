fn main() {
    let json = include_str!("scripts/GammaGen/high_prec_gamma.json");
    println!("JSON content length: {}", json.len());
    match serde_json::from_str::<serde_json::Map<String, serde_json::Value>>(json) {
        Ok(map) => println!("Parsed successfully, entries: {}", map.len()),
        Err(e) => println!("Parse error: {}", e),
    }
}
