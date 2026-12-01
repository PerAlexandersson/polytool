//! BKW symbols: the text parser never panics, and Durand--Kerner either fails
//! with an error or returns finite roots (issue #43), for arbitrary evaluation
//! points including NaN and infinities.
#![no_main]

use libfuzzer_sys::fuzz_target;
use polytool::bkw::{BkwRootOptions, BkwSymbol, Complex64};

fuzz_target!(|data: &[u8]| {
    if data.len() < 16 {
        return;
    }
    let (point, text) = data.split_at(16);
    let Ok(text) = std::str::from_utf8(text) else {
        return;
    };
    let Ok(symbol) = BkwSymbol::parse_z_coefficient_symbol(text) else {
        return;
    };
    if symbol.z_degree() > 24 {
        return;
    }
    let re = f64::from_le_bytes(point[..8].try_into().unwrap());
    let im = f64::from_le_bytes(point[8..].try_into().unwrap());
    let options = BkwRootOptions {
        max_iterations: 60,
        ..BkwRootOptions::default()
    };
    if let Ok(roots) = symbol.roots_at(Complex64::new(re, im), &options) {
        assert!(
            roots.roots.iter().all(|root| root.is_finite()),
            "{text:?} at {re} {im}"
        );
        assert!(roots.max_residual.is_finite());
    }
    let _ = symbol.dominant_tie_at(Complex64::new(re, im), &options);
});
