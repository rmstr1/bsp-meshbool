use crate::builder_util::Param;
use crate::sampling;
use crate::{brushes::brushes_3d, bsp::BspTree3D, trait_aliases::OrderedField};
use gmath::vec2::vec2;
use num_integer::Integer;

pub trait Builder<T> {
    fn build<F>(&self, rng: &mut impl rand::Rng) -> BspTree3D<F>
    where
        F: OrderedField + Integer + From<T>;
}

pub struct ColumnBuilder {
    pub width: Param<i128>,
    pub base_height: Param<i128>,
    pub capital_height: Param<i128>,
    pub full_height: Param<i128>,
    pub notch_size: [i128; 2],
}

impl Builder<i128> for ColumnBuilder {
    fn build<F>(&self, rng: &mut impl rand::Rng) -> BspTree3D<F>
    where
        F: OrderedField + Integer + From<i128>,
    {
        let width = self.width.value(rng);
        let base_height = self.base_height.value(rng);
        let capital_height = self.capital_height.value(rng);
        let full_height = self.full_height.value(rng);
        let body_height = full_height - base_height - capital_height;

        let base =
            brushes_3d::brick_beveled_top::<F>([width + width / 4, width + width / 4, base_height], [width / 16; 3]);

        let mut body =
            brushes_3d::column_notched::<F>([width - width / 3, width, body_height], self.notch_size, 5, rng);
        body.translate([0, 0, base_height]);

        let mut body2 =
            brushes_3d::column_notched::<F>([width, width - width / 3, body_height], self.notch_size, 5, rng);
        body2.translate([0, 0, base_height]);
        body.union(body2);

        let n_slabs = 6;
        let r_jitter = 1.0 / n_slabs as f64 / 3.0;
        let slab_ts = sampling::random_xs_even_spaced_with_uniform_jitter(1.0, r_jitter, n_slabs, rng);
        let slab_ts = sampling::keep_with_prob(&slab_ts, 0.8, rng);
        //let dt_min = min_distance as f64 / capital_height as f64;
        //let min_distance = capital_height / 6;
        //let slab_ts =sampling::random_samples_sorted_min_diff(n_slabs, dt_min, rng);
        let mut capital = brushes_3d::countoured_slabs::<F>(
            &[
                vec2(0.0, width as f64 / 2.0 * 1.2),
                vec2(capital_height as f64, width as f64 * 1.2),
            ],
            &[
                vec2(0.0, width as f64 / 2.0 * 1.2),
                vec2(capital_height as f64, width as f64 / 2.0 * 1.5),
            ],
            &slab_ts,
            capital_height,
            0, //min_distance,
        );
        capital.translate([0, 0, base_height + body_height]);

        body.union(base);
        body.union(capital);

        body
    }
}
