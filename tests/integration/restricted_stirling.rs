//! A negative Laguerre inequality for the row of order 718 of A151509.
//! See doc/restricted-stirling.md for the catalog identity and first failure.

use num_bigint::BigInt;
use polytool::numeric::binomial_bigint;

#[test]
fn blocks_of_size_at_most_five_give_a_nonreal_pair() {
    // At a fixed x keep only the value and two derivatives. Mark the
    // block containing the last element to obtain the five terms.
    let x = -1855i32;
    let mut rows = vec![[BigInt::from(1), BigInt::from(0), BigInt::from(0)]];
    for n in 1..=718 {
        let mut sums = [BigInt::from(0), BigInt::from(0), BigInt::from(0)];
        for j in 1..=n.min(5) {
            let weight = binomial_bigint(n - 1, j - 1);
            for (target, p) in sums.iter_mut().zip(&rows[n - j]) {
                *target += &weight * p;
            }
        }
        let [a, b, c] = sums;
        rows.push([x * &a, a + x * &b, 2 * b + x * c]);
    }
    let [p, d, dd] = &rows[718];
    assert!(d * d < p * dd);
    // Strict rational margin.
    assert!(500 * (d * d) < 319 * (p * dd));
}
