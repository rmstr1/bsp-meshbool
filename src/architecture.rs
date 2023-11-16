use crate::{brushes::brushes_3d, bsp::BspTree3D, trait_aliases::OrderedField};
use gmath::vec2::vec2;
use num_integer::Integer;

pub fn blocky_column<F>(
    width: i128,
    base_height: i128,
    body_height: i128,
    capital_height: i128,
    rng: &mut impl rand::Rng,
) -> BspTree3D<F>
where
    F: OrderedField + Integer + From<i128>,
{
    let base = brushes_3d::brick_beveled_top::<F>([width + width / 4, width + width / 4, base_height], [width / 8; 3]);

    let mut body = brushes_3d::column_notched::<F>(
        [width - width / 3, width, body_height],
        [width / 12, width * 4 / 12],
        5,
        rng,
    );
    body.translate([0, 0, base_height]);

    let mut body2 = brushes_3d::column_notched::<F>(
        [width, width - width / 3, body_height],
        [width / 12, width * 4 / 12],
        5,
        rng,
    );
    body2.translate([0, 0, base_height]);
    body.union(body2);

    //let mut capital =
    //    brushes_3d::brick_beveled_bottom::<F>([width * 2, width + width / 4, capital_height], [width / 8; 3]);
    let mut capital = brushes_3d::countoured_slabs::<F>(
        &[
            vec2(0.0, width as f64 / 2.0 * 1.2),
            vec2(capital_height as f64, width as f64 * 1.2),
        ],
        &[
            vec2(0.0, width as f64 / 2.0 * 1.2),
            vec2(capital_height as f64, width as f64 / 2.0 * 1.5),
        ],
        capital_height,
        5,
        rng,
    );
    capital.translate([0, 0, base_height + body_height]);

    body.union(base);
    body.union(capital);

    body
}
