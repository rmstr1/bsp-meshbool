use super::sweep::extrude_profile;
use crate::bsp::BspTree3D;
use crate::trait_aliases::OrderedField;
use gmath::vec2::vec2;
use gmath::vec3::Vec3;
use num_integer::Integer;

const R_BB: i128 = 100000;

pub fn notch<F>(
    pen_depth: f64,
    width: f64,
    skew: f64,
    center: Vec3<f64>,
    notch_direction: Vec3<f64>,
    up_vector: Vec3<f64>,
    //right_plane_normal: Vec3<f64>,
) -> (BspTree3D<F>, Vec<gmath::vec4::ProjVec4<F>>, Vec<Vec<usize>>)
where
    F: OrderedField + Integer + From<i128>,
{
    let profile_curve = vec![
        vec2(width / 2.0, pen_depth),
        vec2(-width / 2.0, pen_depth),
        vec2(-width / 2.0, 0.0),
        vec2(skew, -pen_depth),
        vec2(width / 2.0, 0.0),
    ];

    extrude_profile(
        F::from(R_BB),
        &profile_curve,
        center,
        notch_direction,
        up_vector,
        width * 4.0,
    )

    //aa_octahedron_z_skewed(pen_depth as i128, pen_depth as i128, width as i128, skew as i128)
    // TODO: extruded 2d profile along z-axis, with edge normal as y
}

#[derive(Copy, Clone, Debug)]
pub struct NotchBuilder {
    pub penetration_depth: f64,
    pub penetration_depth_jitter: f64,
    pub width: f64,
    pub width_jitter: f64,
    pub skew_jitter: f64,
}

impl Default for NotchBuilder {
    fn default() -> Self {
        NotchBuilder {
            penetration_depth: 0.0,
            penetration_depth_jitter: 0.0,
            width: 0.0,
            width_jitter: 0.0,
            skew_jitter: 0.0,
        }
    }
}

impl NotchBuilder {
    pub fn build<F>(
        &self,
        center: Vec3<f64>,
        edge_direction: Vec3<f64>,
        left_plane_normal: Vec3<f64>,
        right_plane_normal: Vec3<f64>,
        rng: &mut impl rand::Rng,
    ) -> BspTree3D<F>
    where
        F: OrderedField + Integer + From<i128>,
    {
        // TODO: use direction, up_vector; + flat part;
        let pen_depth =
            (self.penetration_depth + self.penetration_depth_jitter * rng.gen_range(-1.0..=1.0)).round() as f64;
        let width = (self.width + self.width_jitter * rng.gen_range(-1.0..=1.0)).round() as f64;
        let skew = (self.skew_jitter * rng.gen_range(-1.0..=1.0)).round() as f64;

        let edge_normal = (left_plane_normal + right_plane_normal).normalize();
        let notch_direction = edge_direction.cross(edge_normal);

        notch::<F>(pen_depth, width, skew, center, notch_direction, edge_normal).0
    }
}
