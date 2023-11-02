use num_traits::Float;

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
