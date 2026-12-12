mod test_data;
mod json_codec;
mod generators;

use clap::{Parser, Subcommand};
use std::path::PathBuf;

#[derive(Parser)]
#[command(name = "gamma256 Test Generator")]
#[command(about = "Generate high-precision test data for gamma256 library", long_about = None)]
struct Cli {
    #[command(subcommand)]
    command: Commands,

    /// Output directory for test data
    #[arg(short, long, default_value = "test_data")]
    output_dir: PathBuf,
}

#[derive(Subcommand)]
enum Commands {
    /// Generate random test cases using proptest
    Random {
        /// Number of test cases to generate
        #[arg(short, long, default_value = "1000")]
        count: usize,

        /// Function to test: gamma256, gamma1024, rgamma256, rgamma1024, loggamma256, loggamma1024
        #[arg(short, long)]
        function: String,

        /// Seed for reproducibility (optional)
        #[arg(short, long)]
        seed: Option<u64>,
    },

    /// Generate edge case test data
    EdgeCases {
        /// Function to test
        #[arg(short, long)]
        function: String,
    },

    /// Generate all test data (random + edge cases)
    All {
        /// Number of random test cases
        #[arg(short, long, default_value = "1000")]
        count: usize,

        /// Seed for reproducibility
        #[arg(short, long)]
        seed: Option<u64>,
    },

    /// Validate generated test data
    Validate {
        /// Path to test data file
        #[arg(short, long)]
        input_file: PathBuf,
    },
}

fn main() -> anyhow::Result<()> {
    let cli = Cli::parse();

    std::fs::create_dir_all(&cli.output_dir)?;

    match cli.command {
        Commands::Random { count, function, seed } => {
            generators::generate_random_tests(&cli.output_dir, &function, count, seed)?;
            println!("✓ Generated {} random test cases for {}", count, function);
        }
        Commands::EdgeCases { function } => {
            generators::generate_edge_cases(&cli.output_dir, &function)?;
            println!("✓ Generated edge case tests for {}", function);
        }
        Commands::All { count, seed } => {
            for func in &["gamma256", "gamma1024", "rgamma256", "rgamma1024", 
                         "loggamma256", "loggamma1024"] {
                generators::generate_random_tests(&cli.output_dir, func, count, seed)?;
                generators::generate_edge_cases(&cli.output_dir, func)?;
            }
            println!("✓ Generated all test data");
        }
        Commands::Validate { input_file } => {
            json_codec::validate_test_file(&input_file)?;
            println!("✓ Test file is valid");
        }
    }

    Ok(())
}
