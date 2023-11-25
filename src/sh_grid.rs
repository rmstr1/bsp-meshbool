use gmath::vec3::Vec3;
use std::collections::HashMap;

const INITIAL_CELL_CAPACITY: usize = 4;

/// Used for nearest neighbour search where only neighbours within the distance of the cell size are of interest.
#[derive(Clone, Debug)]
pub struct ShGrid<TData> {
    grid: HashMap<[i64; 3], Vec<(Vec3<f64>, TData)>>,
    scale: f64,
}

impl<TData> ShGrid<TData>
where
    TData: Clone,
{
    pub fn spatial_index(&self, pos: Vec3<f64>) -> [i64; 3] {
        pos.coefs.map(|coef| (coef * self.scale).floor() as i64)
    }

    pub fn new(cell_size: f64) -> Self {
        Self {
            grid: HashMap::new(),
            scale: 1.0 / cell_size,
        }
    }

    pub fn insert(&mut self, point: (Vec3<f64>, TData)) {
        let index = self.spatial_index(point.0);
        self.grid
            .entry(index)
            .and_modify(|vals| vals.push(point.clone()))
            .or_insert({
                let mut val = Vec::with_capacity(INITIAL_CELL_CAPACITY);
                val.push(point);
                val
            });
    }

    pub fn get(&mut self, index: [i64; 3]) -> Option<&Vec<(Vec3<f64>, TData)>> {
        self.grid.get(&index)
    }

    pub fn get_mut(&mut self, index: [i64; 3]) -> Option<&mut Vec<(Vec3<f64>, TData)>> {
        self.grid.get_mut(&index)
    }

    /// returns true if any point in this or the the neighbouring cells of point satisfies collision_fn
    pub fn check_collision(&mut self, point: Vec3<f64>, collision_fn: impl Fn(Vec3<f64>, Vec3<f64>) -> bool) -> bool {
        let [x, y, z] = self.spatial_index(point);
        for x in (x - 1)..=(x + 1) {
            for y in (y - 1)..=(y + 1) {
                for z in (z - 1)..=(z + 1) {
                    if let Some(neighbours) = self.get([x, y, z]) {
                        if neighbours
                            .iter()
                            .any(|(neighbour_pt, _)| collision_fn(*neighbour_pt, point))
                        {
                            return true;
                        }
                    }
                }
            }
        }
        false
    }

    /// inserts point if it is not too close to another point; returns true if the point was inserted
    pub fn insert_non_colliding(
        &mut self,
        point: (Vec3<f64>, TData),
        collision_fn: impl Fn(Vec3<f64>, Vec3<f64>) -> bool,
    ) -> bool {
        if !self.check_collision(point.0, collision_fn) {
            self.insert(point);
            true
        } else {
            false
        }
    }

    pub fn remove(&mut self, remove_point: Vec3<f64>) {
        let index = self.spatial_index(remove_point);
        if let Some(points) = self.get_mut(index) {
            points.retain(|(point, _data)| *point != remove_point);
        }
    }

    pub fn values(&self) -> impl Iterator<Item = &(Vec3<f64>, TData)> {
        self.grid.values().flatten()
    }
}
