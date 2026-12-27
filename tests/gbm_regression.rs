//! Regression: GBM multiplier must be exp((mu - sigma^2/2) dt + sigma dW).
//! Without exp() the price collapsed to ~0 in a single step.

use brownian_motion::GeometricBrownianMotion;

#[test]
fn gbm_log_returns_have_the_right_mean() {
    let (mu, sigma, dt) = (0.05, 0.2, 1.0 / 252.0);
    let gbm = GeometricBrownianMotion::new(mu, sigma, dt);
    let prices = gbm.path(100.0, 100_000);
    assert!(prices.iter().all(|p| *p > 0.0 && p.is_finite()));
    let mean_log_return =
        prices.windows(2).map(|w| (w[1] / w[0]).ln()).sum::<f64>() / (prices.len() - 1) as f64;
    let expected = (mu - 0.5 * sigma * sigma) * dt;
    // sd of the mean over 100k steps is sigma*sqrt(dt)/sqrt(100k) ~ 4e-5.
    assert!(
        (mean_log_return - expected).abs() < 5.0 * 4e-5,
        "mean log return {mean_log_return:e}, expected {expected:e}"
    );
}
