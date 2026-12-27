//! Smallest working use: a Wiener path and a geometric Brownian path,
//! with the two analytics the crate ships.

use brownian_motion::{max_drawdown, quadratic_variation, BrownianMotion, GeometricBrownianMotion};

fn main() {
    let bm = BrownianMotion::new(0.01); // dt = 0.01
    let path = bm.path(1000); // 1000 steps
    assert_eq!(path[0], 0.0);
    assert_eq!(path.len(), 1001);
    let qv = quadratic_variation(&path);
    println!(
        "Wiener path: {} points, quadratic variation {qv:.3} (expect ~10)",
        path.len()
    );
    assert!(qv > 0.0);

    let gbm = GeometricBrownianMotion::new(0.05, 0.2, 1.0 / 252.0);
    let prices = gbm.path(100.0, 252); // one trading year of daily prices
    println!(
        "GBM path: start {:.2}, end {:.2}, max drawdown {:.3}",
        prices[0],
        prices[prices.len() - 1],
        max_drawdown(&prices)
    );
}
