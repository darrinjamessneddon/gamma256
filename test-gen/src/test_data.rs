use serde::{Deserialize, Serialize};

/// Schema version for test data format
pub const SCHEMA_VERSION: &str = "1.0";

/// Metadata about how test data was generated
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct TestMetadata {
    pub schema_version: String,
    pub generated_by: String,
    pub timestamp: String,
    pub function: String,
    pub test_count: usize,
    pub precision_bits: usize,
    pub notes: String,
}

/// A single test case with high-precision input
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct TestCase {
    /// Real part of input as decimal string (maximum precision)
    pub input_real_decimal: String,

    /// Imaginary part of input as decimal string (maximum precision)
    pub input_imag_decimal: String,

    /// Real part of input as hex string for exact bit pattern (optional)
    #[serde(skip_serializing_if = "Option::is_none")]
    pub input_real_hex: Option<String>,

    /// Imaginary part of input as hex string for exact bit pattern (optional)
    #[serde(skip_serializing_if = "Option::is_none")]
    pub input_imag_hex: Option<String>,

    /// Category of test case
    #[serde(skip_serializing_if = "Option::is_none")]
    pub category: Option<String>,

    /// Special values flag (NaN, Inf, etc.)
    #[serde(skip_serializing_if = "Option::is_none")]
    pub special: Option<String>,

    /// Notes about this test case
    #[serde(skip_serializing_if = "Option::is_none")]
    pub notes: Option<String>,
}

impl TestCase {
    pub fn new(real: f64, imag: f64) -> Self {
        Self {
            input_real_decimal: format!("{:.17}", real),
            input_imag_decimal: format!("{:.17}", imag),
            input_real_hex: None,
            input_imag_hex: None,
            category: None,
            special: None,
            notes: None,
        }
    }

    #[allow(dead_code)]
    pub fn with_hex(mut self, real_hex: String, imag_hex: String) -> Self {
        self.input_real_hex = Some(real_hex);
        self.input_imag_hex = Some(imag_hex);
        self
    }

    pub fn with_category(mut self, category: &str) -> Self {
        self.category = Some(category.to_string());
        self
    }

    pub fn with_special(mut self, special: &str) -> Self {
        self.special = Some(special.to_string());
        self
    }

    pub fn with_notes(mut self, notes: &str) -> Self {
        self.notes = Some(notes.to_string());
        self
    }
}

/// Complete test data file structure
#[derive(Debug, Serialize, Deserialize)]
pub struct TestDataFile {
    pub metadata: TestMetadata,
    pub tests: Vec<TestCase>,
}

impl TestDataFile {
    pub fn new(function: &str, test_count: usize, precision_bits: usize, generated_by: &str) -> Self {
        Self {
            metadata: TestMetadata {
                schema_version: SCHEMA_VERSION.to_string(),
                generated_by: generated_by.to_string(),
                timestamp: chrono::Local::now().to_rfc3339(),
                function: function.to_string(),
                test_count,
                precision_bits,
                notes: String::new(),
            },
            tests: Vec::new(),
        }
    }

    pub fn add_test(&mut self, test: TestCase) {
        self.tests.push(test);
    }

    pub fn add_tests(&mut self, tests: Vec<TestCase>) {
        self.tests.extend(tests);
    }

    pub fn set_notes(&mut self, notes: &str) {
        self.metadata.notes = notes.to_string();
    }

    pub fn write_to_file(&mut self, path: &std::path::Path) -> anyhow::Result<()> {
        self.metadata.test_count = self.tests.len();
        let json = serde_json::to_string_pretty(&self)?;
        std::fs::write(path, json)?;
        Ok(())
    }

    pub fn read_from_file(path: &std::path::Path) -> anyhow::Result<Self> {
        let json = std::fs::read_to_string(path)?;
        let data = serde_json::from_str(&json)?;
        Ok(data)
    }
}
