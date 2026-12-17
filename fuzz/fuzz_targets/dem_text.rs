//! The `.dem` parser on arbitrary text; what parses is loaded and decoded.
#![no_main]
use libfuzzer_sys::fuzz_target;
use rust_matching::Dem;

mod common;

fuzz_target!(|data: &[u8]| {
    let text = String::from_utf8_lossy(data);
    if let Ok(dem) = Dem::from_dem_str(&text) {
        common::load_and_decode(&dem, data);
    }
});
