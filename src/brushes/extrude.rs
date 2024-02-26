use super::util::connecting_triangles;
use crate::bsp::BspTree3D;
use crate::primitives_3d::Plane3D;
use crate::trait_aliases::OrderedField;
use gmath::vec2::Vec2;
use gmath::vec3::Vec3;
use gmath::vec4::ProjVec4;
use num_integer::Integer;
use rand::prelude::*;

pub fn extrude_profile<F>(
    bb_size: F,
    profile_curve: &[Vec2<f64>],
    center: Vec3<f64>,
    forward_vector: Vec3<f64>,
    up_vector: Vec3<f64>,
    thickness: f64,
) -> (BspTree3D<F>, Vec<ProjVec4<F>>, Vec<Vec<usize>>)
where
    F: OrderedField + Integer + From<i128>,
{
    let right_vector = up_vector.cross(forward_vector);

    let (a_verts, b_verts): (Vec<_>, Vec<_>) = profile_curve
        .iter()
        .map(|point| {
            let a_f64 = (center + right_vector * point.x() + up_vector * point.y() - forward_vector * thickness / 2.0)
                .with_w(1.0);
            let b_f64 = (center + right_vector * point.x() + up_vector * point.y() + forward_vector * thickness / 2.0)
                .with_w(1.0);

            (
                ProjVec4::new(a_f64.coefs.map(|coef| F::from((coef * 1000.0).round() as i128))),
                ProjVec4::new(b_f64.coefs.map(|coef| F::from((coef * 1000.0).round() as i128))),
            )
        })
        .unzip();

    let verts: Vec<_> = a_verts.into_iter().chain(b_verts.into_iter()).collect();
    let mut faces: Vec<_> = connecting_triangles(verts.len() / 2, 0, verts.len(), true)
        .map(|tri| tri.to_vec())
        .collect();

    let mut bsp = BspTree3D::new(bb_size);

    let mut rng = thread_rng();
    faces.shuffle(&mut rng);
    bsp.add_facelist(&verts, &faces);

    let convert = |v: Vec3<f64>| Vec3::<F>::new(v.coefs.map(|coef| F::from((coef * 1.0).round() as i128)));

    bsp.cut(Plane3D::from_n_and_r0(
        convert(-forward_vector * 1000.0),
        convert(center - forward_vector * thickness / 2.0),
    ));

    bsp.cut(Plane3D::from_n_and_r0(
        convert(forward_vector * 1000.0),
        convert(center + forward_vector * thickness / 2.0),
    ));

    (bsp, verts, faces)
}
