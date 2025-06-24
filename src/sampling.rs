use crate::interpolation::lerp;
use crate::sh_grid::ShGrid;
use gmath::KVec;
use gmath::Vec3;
use gmath::combinatorics::binomial;
use gmath::{Vec2, vec2};

//// sample from uniform distribution on unit circle
pub fn random_direction(rng: &mut impl rand::Rng) -> Vec2<f64> {
    let phi = rng.random::<f64>() * std::f64::consts::TAU;
    Vec2::new([phi.cos(), phi.sin()])
}

/// sample from uniform distribution on unit disk
pub fn random_uniform_on_disk(rng: &mut impl rand::Rng) -> Vec2<f64> {
    let phi = rng.random::<f64>() * std::f64::consts::TAU;
    let r = rng.random::<f64>().sqrt();
    Vec2::new([r * phi.cos(), r * phi.sin()])
}

/// sample from uniform distribution on annulus (ring brtween r1 and r2)
/// NOTE: assumes r_min < r_max
pub fn random_uniform_on_annulus(r_min: f64, r_max: f64, rng: &mut impl rand::Rng) -> Vec2<f64> {
    let theta = std::f64::consts::TAU * rng.random::<f64>();
    let rmin_sqared = r_min * r_min;
    let rmax_sqared = r_max * r_max;
    let r = (rng.random::<f64>() * (rmax_sqared - rmin_sqared) + rmin_sqared).sqrt();
    vec2(theta.cos(), theta.sin()) * r
}

/// sample from uniform distribution on triangle
pub fn random_uniform_on_triangle<const DIM: usize>(
    [a, b, c]: &[KVec<f64, 1, DIM, 0, 0>; 3],
    rng: &mut impl rand::Rng,
) -> KVec<f64, 1, DIM, 0, 0>
where
    [(); 2_usize.pow((DIM + 0 + 0) as u32)]:,
    [(); DIM + 0 + 0 + 1]:,
    [(); binomial(DIM + 0 + 0, 1)]:,
{
    let ab = *b - a;
    let ac = *c - a;
    let s = rng.random::<f64>();
    let t = rng.random::<f64>();
    if s + t <= 1.0 {
        *a + ab * s + ac * t
    } else {
        *a + ab * (1.0 - s) + ac * (1.0 - t)
    }
}

/// 2D Bridsons algorithm for generatind 2d posson noise in range (0..width, 0..height)
/// https://www.cs.ubc.ca/~rbridson/docs/bridson-siggraph07-poissondisk.pdf
/// typical K: 30
/// TODO: 3D
pub fn poisson_disk_2d<const K: usize>(
    width: f64,
    height: f64,
    min_dist: f64,
    rng: &mut impl rand::Rng,
) -> impl Iterator<Item = Vec2<f64>> {
    // get grid cell from point coords; TODO: wrap index?
    fn grid_coords(p: Vec2<f64>, cell_size: f64) -> (usize, usize) {
        (
            (p.x() / cell_size).floor() as usize,
            (p.y() / cell_size).floor() as usize,
        )
    }

    // check nearby grid cells if p is far enough from othe sample points
    fn fits(
        p: Vec2<f64>,
        min_dist: f64,
        grid: &[Vec<Option<Vec2<f64>>>],
        grid_x: usize,
        grid_y: usize,
        grid_width: usize,
        grid_height: usize,
    ) -> bool {
        let x_min = (grid_x as i32 - 2).max(0) as usize; // TODO: wrap?
        let x_max = (grid_x + 3).min(grid_width);
        let y_min = (grid_y as i32 - 2).max(0) as usize; // TODO: wrap?
        let y_max = (grid_y + 3).min(grid_height);
        for x in x_min..x_max {
            for y in y_min..y_max {
                if let Some(g) = grid[x][y] {
                    // TODO: user provided norm?
                    if (p - g).norm() <= min_dist {
                        return false;
                    }
                }
            }
        }
        true
    }

    let cell_size = min_dist / 2.0_f64.sqrt(); // DIM.sqrt

    let grid_width = (width / cell_size).ceil() as usize;
    let grid_height = (height / cell_size).ceil() as usize;

    let mut grid: Vec<Vec<_>> = vec![vec![None; grid_height]; grid_width];

    let p = vec2(width * rng.random::<f64>(), height * rng.random::<f64>());
    let mut active_list = vec![p];

    let (grid_x, grid_y) = grid_coords(p, cell_size);
    grid[grid_x][grid_y] = Some(p);

    while !active_list.is_empty() {
        let index = rng.random_range(0..active_list.len());
        let q = active_list[index];

        let mut found = false;
        for _ in 0..K {
            let p = q + random_uniform_on_annulus(min_dist, min_dist * 2.0, rng); // TODO: better sampling?

            if !(&0.0 <= p.x() && p.x() < &width && &0.0 <= p.y() && p.y() < &height) {
                // p is outside of grid;
                // TODO: wrap p??
                continue;
            }

            let (grid_x, grid_y) = grid_coords(p, cell_size);

            if fits(p, min_dist, &grid, grid_x, grid_y, grid_width, grid_height) {
                grid[grid_x][grid_y] = Some(p);
                active_list.push(p);
                found = true;
                break;
            }
        }

        if !found {
            // rm index from active list
            let last_item = active_list.pop().unwrap();
            if index < active_list.len() {
                active_list[index] = last_item;
            }
        }
    }

    grid.into_iter().flatten().flatten()
}

/// sample random points on curve; remove points that are too close
pub fn random_samples_sorted_min_diff(n_samples: usize, dt_min: f64, rng: &mut impl rand::Rng) -> Vec<f64> {
    let mut ts: Vec<f64> = (0..n_samples).map(|_| rng.random::<f64>()).collect();
    ts.sort_unstable_by(|a, b| a.partial_cmp(b).unwrap());

    // filter out ts that are too close to the previous t
    let mut ts_filtered = Vec::with_capacity(ts.len());
    ts_filtered.push(ts[0]);

    let mut last_t = ts[0];
    for t in ts.into_iter().skip(1) {
        if (t - last_t) > dt_min {
            last_t = t;
            ts_filtered.push(t);
        }
    }

    ts_filtered
}

/// returns y value at x, where curve consists of points sorted by strictly increasing x values.
pub fn value_at(curve: &[Vec2<f64>], x: f64) -> f64 {
    let (index, a) = curve
        .iter()
        .enumerate()
        .find(|(_index, point)| point.x() <= &x)
        .unwrap();
    let b = curve.get(index + 1).unwrap_or(a);
    let segment_length = b.x() - a.x();
    let t = (x - a.x()) / segment_length;
    lerp(*a.y(), *b.y(), t)
}

/// sample random points on curve; remove points that are too close
/// returns: (point, curve segment index)
pub fn random_points_on_curve_with_min_distance<const DIM: usize>(
    curve: &[KVec<f64, 1, DIM, 0, 0>],
    min_distance_on_curve: f64,
    n_samples: usize,
    rng: &mut impl rand::Rng,
) -> impl Iterator<Item = (KVec<f64, 1, DIM, 0, 0>, usize)>
where
    [(); 2_usize.pow((DIM + 0 + 0) as u32)]:,
    [(); DIM + 0 + 0 + 1]:,
    [(); binomial(DIM + 0 + 0, 1)]:,
{
    let segments: Vec<_> = curve
        .windows(2)
        .map(|window| {
            let a = window[0];
            let b = window[1];
            let length = (a - b).norm();
            (a, b, length)
        })
        .collect();

    let curve_length = segments.iter().fold(0.0, |acc, (_, _, length)| acc + length);
    let dt_min = min_distance_on_curve / curve_length;

    random_samples_sorted_min_diff(n_samples, dt_min, rng).into_iter().scan(
        (0, 0.0),
        move |(current_segment_id, acc_length), t| {
            let sample_dist = t * curve_length;

            let mut segment = segments[*current_segment_id];
            while *acc_length + segment.2 < sample_dist {
                *acc_length += segment.2;
                *current_segment_id += 1;
                segment = segments[*current_segment_id];
            }

            let local_t = (sample_dist - *acc_length) / curve_length;
            Some((segment.0.lerp(&segment.1, local_t), *current_segment_id))
        },
    )
}

/// uniformly distributted random points on segments
/// returns: (point, segment index)
pub fn random_points_on_segments<const DIM: usize>(
    segments: &[[KVec<f64, 1, DIM, 0, 0>; 2]],
    n_samples: usize,
    rng: &mut impl rand::Rng,
) -> impl Iterator<Item = (KVec<f64, 1, DIM, 0, 0>, usize)>
where
    [(); 2_usize.pow((DIM + 0 + 0) as u32)]:,
    [(); DIM + 0 + 0 + 1]:,
    [(); binomial(DIM + 0 + 0, 1)]:,
{
    assert!(!segments.is_empty());
    let segments_with_length: Vec<_> = segments
        .iter()
        .map(|[a, b]| {
            let length = (*a - b).norm();
            (*a, *b, length)
        })
        .collect();

    let curve_length = segments_with_length
        .iter()
        .fold(0.0, |acc, (_, _, length)| acc + length);

    let mut ts: Vec<f64> = (0..n_samples).map(|_| rng.random::<f64>()).collect();
    ts.sort_unstable_by(|a, b| a.partial_cmp(b).unwrap());

    ts.into_iter()
        .scan((0, 0.0), move |(current_segment_id, acc_length), t| {
            let sample_dist = t * curve_length;

            let mut segment = segments_with_length[*current_segment_id];
            while *acc_length + segment.2 < sample_dist {
                *acc_length += segment.2;
                *current_segment_id += 1;
                segment = segments_with_length[*current_segment_id];
            }

            let local_t = (sample_dist - *acc_length) / segment.2;
            Some((segment.0.lerp(&segment.1, local_t), *current_segment_id))
        })
}

/// uniformly distributted random points on segments; reject samples within min_distance of existing sample in 3d space
/// returns: (point, segment index)
pub fn random_points_on_segments_with_min_distance(
    segments: &[[Vec3<f64>; 2]],
    min_distance: f64,
    n_samples: usize,
    rng: &mut impl rand::Rng,
) -> Vec<(Vec3<f64>, usize)> {
    let mut sh_grid = ShGrid::<usize>::new(min_distance);
    for point in random_points_on_segments(segments, n_samples, rng) {
        sh_grid.insert_non_colliding(point, |a, b| (a - b).norm() < min_distance);
    }
    sh_grid.values().copied().collect()
}

// points even spaced between 0.0 and max, with uniform jitter
pub fn random_xs_even_spaced_with_uniform_jitter(
    max: f64,
    jitter: f64,
    n_samples: usize,
    rng: &mut impl rand::Rng,
) -> Vec<f64> {
    let d = max / (n_samples + 1) as f64;
    (0..n_samples)
        .map(|index| d * (index + 1) as f64 + rng.random_range(-jitter..=jitter))
        .collect()
}

pub fn keep_with_prob<T>(samples: &[T], keep_prob: f64, rng: &mut impl rand::Rng) -> Vec<T>
where
    T: Clone,
{
    samples.iter().cloned().filter(|_| rng.random_bool(keep_prob)).collect()
}
