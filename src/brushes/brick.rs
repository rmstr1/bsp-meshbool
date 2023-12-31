use super::brush_builder::BrushBuilder;
use super::notch::NotchBuilder;
use crate::brushes::brushes_3d;
use crate::bsp::BspTree3D;
use crate::builder_util::Param;
use crate::sampling;
use crate::trait_aliases::OrderedField;
use num_bigint::ToBigInt;
use num_integer::Integer;
use num_traits::ToPrimitive;

pub struct BrickBuilder {
    pub size: [Param<i128>; 3],
    pub bevel: Option<Bevel>,
    pub notch_builder: Option<(NotchBuilder, usize)>,
}

pub enum Bevel {
    Edges([Param<i128>; 3], [bool; 3]),
    Corners(Param<i128>),
}

impl Default for BrickBuilder {
    fn default() -> Self {
        BrickBuilder {
            size: [Param::Value(0), Param::Value(0), Param::Value(0)],
            bevel: None,
            notch_builder: None,
        }
    }
}

impl BrushBuilder<i128> for BrickBuilder {
    fn build<F>(&self, rng: &mut impl rand::Rng) -> BspTree3D<F>
    where
        F: OrderedField + Integer + From<i128> + ToPrimitive + ToBigInt,
    {
        let size = self.size.clone().map(|param| param.value(rng));

        let mut brick = match &self.bevel {
            Some(Bevel::Edges(bevel, which)) => brushes_3d::brick_beveled_core(
                size,
                bevel.clone().map(|param| param.value(rng)),
                which[0],
                which[1],
                which[2],
            ),
            Some(Bevel::Corners(depth)) => brushes_3d::brick_clipped(size, depth.value(rng), rng),
            None => brushes_3d::brick(size),
        };

        if let Some((notch_builder, n_samples)) = &self.notch_builder {
            let notches_base = brushes_3d::brick::<F>(size);
            // let edges = notches_base.edges_filtered(0.0, std::f64::consts::TAU / 3.0); // TODO: filter params.
            let edges = notches_base.edges();
            let edges_f64: Vec<_> = edges
                .iter()
                .map(|([a, b], _)| [a.to_vec3_f64(), b.to_vec3_f64()])
                .collect();

            let notch_samples = sampling::random_points_on_segments_with_min_distance(
                &edges_f64,
                notch_builder.min_distance,
                *n_samples,
                rng,
            );

            for (pos, edge_id) in notch_samples {
                let ([a, b], [face_a, face_b]) = &edges[edge_id];
                let n_a = face_a.normal_vector_f64();
                let n_b = face_b.normal_vector_f64();
                let notch =
                    notch_builder.build::<F>(pos, (b.to_vec3_f64() - a.to_vec3_f64()).normalize(), n_a, n_b, rng);
                brick.subtract(notch);
            }
        }

        brick
    }
}
