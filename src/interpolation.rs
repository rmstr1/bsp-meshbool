use num_traits::Float;

// interpolation
pub fn lerp<F>(a: F, b: F, t: F) -> F
where
    F: Float,
{
    (F::one() - t) * a + t * b
}

/// 1d cubic bezier with given values a = y at t = 0.0, b = y at t = 1.0, and slopes k1 = dy/dt at t = 0.0, and k2 = dy/dt at t=1.0
pub fn interpk2<F>(a: F, b: F, k1: F, k2: F, t: F) -> F
where
    F: Float,
{
    let one_third = F::from(1.0 / 3.0_f64).unwrap();
    let p1 = a + k1 * one_third;
    let p2 = b - k2 * one_third;
    interp_1d_cubic_bezier(a, b, p1, p2, t)
}

/// 1d cubic bezier with handle x values at t= 1/3 and t= 2/3 , and y values as p1 and p2
pub fn interp_1d_cubic_bezier<F>(a: F, b: F, p1: F, p2: F, t: F) -> F
where
    F: Float,
{
    let three = F::from(3.0).unwrap();
    return a * (F::one() - t).powi(3)
        + three * p1 * (F::one() - t).powi(2) * t
        + three * p2 * (F::one() - t) * t.powi(2)
        + b * t.powi(3);
}

pub fn periodic_steps<F>(t: F, periods: u32, phase: F) -> F
where
    F: Float,
{
    let t_1 = (t * F::from(periods).unwrap() + phase) % F::one();
    if t_1 < F::from(0.5).unwrap() {
        F::zero()
    } else {
        F::one()
    }
}
