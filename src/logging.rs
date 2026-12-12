//! Custom logging module that works in no_std environments
//!
//! This module provides logging macros that are compatible with no_std.
//! In test mode, debug output is logged; otherwise these are no-ops.

/// Debug logging macro that only works in test environments
/// 
/// In no_std, this is a no-op since stderr is not available.
/// Usage: debug_eprintln!("message: {}", value);
#[macro_export]
macro_rules! debug_eprintln {
    ($($arg:tt)*) => {
        // This macro is designed to be a no-op in no_std environments
        // In test mode with std available, it would print to stderr
        // For now, it's intentionally a no-op
        #[allow(unused)]
        {
            let _ = ();
        }
    };
}
