use gmath::vec2::{vec2, Vec2};

//// sample from uniform distribution on unit circle
pub fn random_direction(rng: &mut impl rand::Rng) -> Vec2<f64> {
    let phi = rng.gen::<f64>() * std::f64::consts::TAU;
    Vec2::new([phi.cos(), phi.sin()])
}

/// sample from uniform distribution on unit disk
pub fn random_uniform_on_disk(rng: &mut impl rand::Rng) -> Vec2<f64> {
    let phi = rng.gen::<f64>() * std::f64::consts::TAU;
    let r = rng.gen::<f64>().sqrt();
    Vec2::new([r * phi.cos(), r * phi.sin()])
}

/// sample from uniform distribution on annulus (ring brtween r1 and r2).
/// NOTE: assumes r_min < r_max
pub fn random_uniform_on_annulus(r_min: f64, r_max: f64, rng: &mut impl rand::Rng) -> Vec2<f64> {
    let theta = std::f64::consts::TAU * rng.gen::<f64>();
    let rmin_sqared = r_min * r_min;
    let rmax_sqared = r_max * r_max;
    let r = (rng.gen::<f64>() * (rmax_sqared - rmin_sqared) + rmin_sqared).sqrt();
    vec2(theta.cos(), theta.sin()) * r
}

/// 2D Bridsons algorithm for generatind 2d posson noise in range (0..width, 0..height)
/// https://www.cs.ubc.ca/~rbridson/docs/bridson-siggraph07-poissondisk.pdf
/// typical K: 30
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

    let p = vec2(width * rng.gen::<f64>(), height * rng.gen::<f64>());
    let mut active_list = vec![p];

    let (grid_x, grid_y) = grid_coords(p, cell_size);
    grid[grid_x][grid_y] = Some(p);

    while !active_list.is_empty() {
        let index = rng.gen_range(0..active_list.len());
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
