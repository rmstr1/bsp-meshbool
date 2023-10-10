use num_traits::Float;

// https://www.source-code.biz/snippets/typescript/akima/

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

// 3D curves
// TODO: b-spline, bezier, rational bezier, nurbs

// https://www.codeproject.com/Articles/1095142/Generate-and-understand-NURBS-curves
// The NURBS Book
// https://link.springer.com/book/10.1007/978-3-642-97385-7

//N_i_p(u)
//P: degree of polynomial
//i: current index into knot vector
//u: value of the current curve point
pub fn b_spline_basis<F, const P: usize>(i: usize, knots: &[F], u: F) -> F
where
    F: Float,
    [(); P + 1]:,
{
    let mut ns = [F::zero(); P + 1];
    let mut saved;
    let mut temp;

    // special cases
    let m = knots.len() - 1;
    if (i == 0 && u == knots[0]) || (i == (m - P - 1) && u == knots[m]) {
        return F::one();
    }

    // finite support
    if u < knots[i] || u >= knots[i + P + 1] {
        return F::zero();
    }

    // initialize zeroth degree functions
    for j in 0..=P {
        if u >= knots[i + j] && u < knots[i + j + 1] {
            ns[j] = F::one();
        } else {
            ns[j] = F::zero();
        }
    }

    // compute triangular table
    for k in 1..=P {
        if ns[0] == F::zero() {
            saved = F::zero();
        } else {
            saved = ((u - knots[i]) * ns[0]) / (knots[i + k] - knots[i]);
        }

        for j in 0..=(P - k) {
            let left = knots[i + j + 1];
            let right = knots[i + j + k + 1];

            if ns[j + 1] == F::zero() {
                ns[j] = saved;
                saved = F::zero();
            } else {
                temp = ns[j + 1] / (right - left);
                ns[j] = saved + (right - u) * temp;
                saved = (u - left) * temp;
            }
        }
    }

    return ns[0];
}
