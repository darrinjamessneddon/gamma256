#[cfg(test)]
mod test_json {
    #[test]
    fn test_parse_json() {
        let json = include_str!(concat!(env!("CARGO_MANIFEST_DIR"), "/scripts/GammaGen/high_prec_gamma.json"));
        println!("JSON length: {}", json.len());
        println!("First 100 chars: {}", &json[..100.min(json.len())]);
        
        match serde_json::from_str::<serde_json::Map<String, serde_json::Value>>(json) {
            Ok(map) => println!("SUCCESS: Parsed {} entries", map.len()),
            Err(e) => println!("ERROR: {}", e),
        }
    }
}
