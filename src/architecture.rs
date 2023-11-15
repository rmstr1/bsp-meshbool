use crate::{brushes::brushes_3d, bsp::BspTree3D, trait_aliases::OrderedField};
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

    let mut body = brushes_3d::column_notched::<F>(width, width, body_height, 5, rng);
    body.translate([0, 0, base_height]);

    let mut capital =
        brushes_3d::brick_beveled_bottom::<F>([width * 2, width + width / 4, capital_height], [width / 8; 3]);
    capital.translate([0, 0, base_height + body_height]);

    body.union(base);
    body.union(capital);

    body
}
