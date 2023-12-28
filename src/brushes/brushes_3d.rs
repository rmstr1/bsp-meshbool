use super::sweep::extrude_profile;
use crate::bsp::BspTree3D;
use crate::interpolation::lerp;
use crate::polymesh::PolyMesh;
use crate::primitives_3d::{Plane3D, Point3D};
use crate::sampling;
use crate::trait_aliases::OrderedField;
use gmath::kvec::KVec;
use gmath::vec2::{vec2, Vec2};
use gmath::vec3::{vec3, Vec3};
use num_bigint::ToBigInt;
use num_integer::Integer;
use num_traits::ToPrimitive;

const R_BB: i128 = 10000;

fn plane_coords_from_n_and_r0(n: Vec3<f64>, r0: Vec3<f64>) -> [f64; 4] {
    let w = -n.dot(r0);
    [*n.x(), *n.y(), *n.z(), w]
}

/// generate random Vec3 uniformly distributed on teh surface of the unit sphere
pub fn random_direction(rng: &mut impl rand::Rng) -> Vec3<f64> {
    //let mut rng = rand::thread_rng();
    let u = 2.0 * rng.gen::<f64>() - 1.0;
    let phi = 2.0 * std::f64::consts::PI * rng.gen::<f64>();
    let x = (1.0 - u * u).sqrt() * phi.cos();
    let y = (1.0 - u * u).sqrt() * phi.sin();
    let z = u;
    Vec3::new([x, y, z])
}

pub fn random_convex<F>(r: f64, n_planes: usize, rng: &mut impl rand::Rng) -> BspTree3D<F>
where
    F: OrderedField + From<i128>,
{
    let mut brush_bsptree = BspTree3D::<F>::new(F::from(R_BB));
    for _ in 0..n_planes {
        let dir = random_direction(rng);

        let coords = plane_coords_from_n_and_r0(dir * 1000.0, dir * r);
        let split_plane = Plane3D {
            inner: KVec::new(coords.map(|coord| F::from(coord.round() as i128))),
        };

        brush_bsptree.cut(split_plane);
    }
    brush_bsptree
}

pub fn cylinder<F>(axis: Vec3<f64>, start_vector: Vec3<f64>, r: f64, h: f64, n_planes: usize) -> BspTree3D<F>
where
    F: OrderedField + From<i128>,
{
    let up_vector = axis.cross(start_vector);

    let mut brush_bsptree = BspTree3D::<F>::new(F::from(R_BB));

    let top_coords = plane_coords_from_n_and_r0(axis * 1000.0, axis * h / 2.0);
    let top_plane = Plane3D {
        inner: KVec::new(top_coords.map(|coord| F::from(coord.round() as i128))),
    };

    let bottom_coords = plane_coords_from_n_and_r0(axis * -1000.0, axis * h / -2.0);
    let bottom_plane = Plane3D {
        inner: KVec::new(bottom_coords.map(|coord| F::from(coord.round() as i128))),
    };

    brush_bsptree.cut(top_plane);
    brush_bsptree.cut(bottom_plane);

    for index in 0..n_planes {
        let phi = std::f64::consts::TAU * (index as f64 / n_planes as f64);
        let x = phi.cos();
        let y = phi.sin();

        let dir = start_vector * x + up_vector * y;

        let coords = plane_coords_from_n_and_r0(dir * 1000.0, dir * r);
        let split_plane = Plane3D {
            inner: KVec::new(coords.map(|coord| F::from(coord.round() as i128))),
        };

        brush_bsptree.cut(split_plane);
    }

    brush_bsptree
}

// round arch with center at bottom
pub fn round_arch_3d(r: i128, h: i128, thickness: i128, n_quarter_turn_planes: usize) -> BspTree3D<i128> {
    let mut cylinder = cylinder(
        vec3(1.0, 0.0, 0.0),
        vec3(0.0, 0.0, 1.0),
        r as f64,
        thickness as f64,
        n_quarter_turn_planes * 4,
    );
    cylinder.translate([0, 0, h - r]);

    let mut base = aa_box_centered(thickness / 2, r, (h - r) / 2);
    base.translate([0, 0, (h - r) / 2]);

    base.union(cylinder);

    base
}

pub fn aa_box<F>(width: i128, depth: i128, height: i128) -> BspTree3D<F>
where
    F: OrderedField + From<i128>,
{
    let mut base = BspTree3D::<F>::new(F::from(R_BB));

    for (normal, d) in [
        (vec3(F::one(), F::zero(), F::zero()), F::from(width)),
        (vec3(F::zero(), F::one(), F::zero()), F::from(depth)),
        (vec3(F::zero(), F::zero(), F::one()), F::from(height)),
    ] {
        let cut_plane = Plane3D::from_n_and_r0(-normal.clone(), vec3(F::zero(), F::zero(), F::zero()));
        base.cut(cut_plane);
        let cut_plane = Plane3D::from_n_and_r0(normal.clone(), normal * d);
        base.cut(cut_plane);
    }

    base
}

pub fn aa_box_centered<F>(rx: i128, ry: i128, rz: i128) -> BspTree3D<F>
where
    F: OrderedField + From<i128>,
{
    let mut base = BspTree3D::<F>::new(F::from(R_BB));

    for (normal, r) in [
        (vec3(F::one(), F::zero(), F::zero()), F::from(rx)),
        (vec3(F::zero(), F::one(), F::zero()), F::from(ry)),
        (vec3(F::zero(), F::zero(), F::one()), F::from(rz)),
    ] {
        let cut_plane = Plane3D::from_n_and_r0(-normal.clone(), -normal.clone() * r.clone());
        base.cut(cut_plane);
        let cut_plane = Plane3D::from_n_and_r0(normal.clone(), normal * r);
        base.cut(cut_plane);
    }

    base
}

// 3d box cross polytope
pub fn aa_octahedron_z_skewed<F>(rx: i128, ry: i128, rz: i128, z_skew: i128) -> BspTree3D<F>
where
    F: OrderedField + From<i128>,
{
    let mut base = BspTree3D::<F>::new(F::from(R_BB));
    let x = vec3(F::one(), F::zero(), F::zero()) * F::from(rx);
    let y = vec3(F::zero(), F::one(), F::zero()) * F::from(ry);
    let z = vec3(F::zero(), F::zero(), F::one()) * F::from(rz);
    let zs = vec3(F::zero(), F::zero(), F::one()) * F::from(z_skew);

    let cut_plane = Plane3D::from_positions(x.clone(), y.clone(), z.clone() + zs.clone());
    base.cut(cut_plane);
    let cut_plane = Plane3D::from_positions(y.clone(), -x.clone(), z.clone() + zs.clone());
    base.cut(cut_plane);
    let cut_plane = Plane3D::from_positions(-x.clone(), -y.clone(), z.clone() + zs.clone());
    base.cut(cut_plane);
    let cut_plane = Plane3D::from_positions(-y.clone(), x.clone(), z.clone() + zs.clone());
    base.cut(cut_plane);

    //---

    let cut_plane = Plane3D::from_positions(y.clone(), x.clone(), -z.clone() + zs.clone());
    base.cut(cut_plane);
    let cut_plane = Plane3D::from_positions(x.clone(), -y.clone(), -z.clone() + zs.clone());
    base.cut(cut_plane);
    let cut_plane = Plane3D::from_positions(-x.clone(), y.clone(), -z.clone() + zs.clone());
    base.cut(cut_plane);
    let cut_plane = Plane3D::from_positions(-y.clone(), -x.clone(), -z.clone() + zs.clone());
    base.cut(cut_plane);

    base
}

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

pub fn aa_box_base_centered<F>(rx: i128, ry: i128, h: i128) -> BspTree3D<F>
where
    F: OrderedField + From<i128>,
{
    let mut base = BspTree3D::<F>::new(F::from(R_BB));

    for (normal, r) in [
        (vec3(F::one(), F::zero(), F::zero()), F::from(rx)),
        (vec3(F::zero(), F::one(), F::zero()), F::from(ry)),
    ] {
        let cut_plane = Plane3D::from_n_and_r0(-normal.clone(), -normal.clone() * r.clone());
        base.cut(cut_plane);
        let cut_plane = Plane3D::from_n_and_r0(normal.clone(), normal * r);
        base.cut(cut_plane);
    }

    let z_normal = vec3(F::zero(), F::zero(), F::one());
    let cut_plane = Plane3D::from_n_and_r0(-z_normal.clone(), vec3(F::zero(), F::zero(), F::zero()));
    base.cut(cut_plane);
    let cut_plane = Plane3D::from_n_and_r0(z_normal, vec3(F::zero(), F::zero(), F::one()) * F::from(h));
    base.cut(cut_plane);

    base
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

pub fn notches_on_z_edge<F>(
    start: Vec3<f64>,
    end: Vec3<f64>,
    edge_normal: Vec3<f64>,
    n_samples: usize,
    notch_builder: NotchBuilder,
    rng: &mut impl rand::Rng,
) -> impl Iterator<Item = BspTree3D<F>> + '_
where
    F: OrderedField + Integer + From<i128>,
{
    let direction = vec3(0.0, 0.0, 1.0);
    let min_distance = notch_builder.width / 3.0;
    let points: Vec<_> =
        sampling::random_points_on_curve_with_min_distance(&[start, end], min_distance, n_samples, rng).collect();
    points
        .into_iter()
        .map(move |(pos, _)| notch_builder.build(pos, direction, edge_normal, edge_normal, rng))
}

/// bevel defines distance on face-plane of new edge from original edge
pub fn column_notched<F>(
    size: [i128; 3],
    notch_size: [i128; 2],
    n_notches: usize,
    rng: &mut impl rand::Rng,
) -> BspTree3D<F>
where
    F: OrderedField + Integer + From<i128>,
{
    let rx = size[0] / 2;
    let ry = size[1] / 2;
    let h = size[2];

    let penetration_depth = notch_size[0] as f64;
    let width = notch_size[1] as f64;
    let notch_builder = NotchBuilder {
        penetration_depth,
        penetration_depth_jitter: penetration_depth / 2.0,
        width,
        width_jitter: width / 2.0,
        skew_jitter: penetration_depth,
    };

    let mut base = aa_box_base_centered::<F>(rx, ry, h);

    for corner in [
        vec3(-1.0, -1.0, 1.0),
        vec3(1.0, -1.0, 1.0),
        vec3(1.0, 1.0, 1.0),
        vec3(-1.0, 1.0, 1.0),
    ] {
        let a = corner * vec3(rx as f64, ry as f64, 1.0);
        let b = a + vec3(0.0, 0.0, h as f64);
        let edge_normal = vec3(*corner.x(), *corner.y(), 0.0).normalize();
        for notch in notches_on_z_edge(a, b, edge_normal, n_notches, notch_builder, rng) {
            base.subtract(notch);
        }
    }

    base
}

fn brick_edge_normals() -> Vec<[i128; 3]> {
    vec![
        [1, 1, 0],
        [-1, 1, 0],
        [1, -1, 0],
        [-1, -1, 0],
        [1, 0, 1],
        [-1, 0, 1],
        [1, 0, -1],
        [-1, 0, -1],
        [0, 1, 1],
        [0, -1, 1],
        [0, 1, -1],
        [0, -1, -1],
    ]
}

fn brick_corner_normals() -> Vec<[i128; 3]> {
    vec![
        [1, 1, 1],
        [-1, 1, 1],
        [1, -1, 1],
        [1, 1, -1],
        [-1, -1, 1],
        [1, -1, -1],
        [-1, 1, -1],
        [-1, -1, -1],
    ]
}

pub fn brick<F>(size: [i128; 3]) -> BspTree3D<F>
where
    F: OrderedField + Integer + From<i128>,
{
    brick_beveled_core(size, [0; 3], false, false, false)
}

pub fn brick_beveled<F>(size: [i128; 3], bevel: [i128; 3]) -> BspTree3D<F>
where
    F: OrderedField + Integer + From<i128>,
{
    brick_beveled_core(size, bevel, true, true, true)
}

pub fn brick_beveled_z<F>(size: [i128; 3], bevel: [i128; 3]) -> BspTree3D<F>
where
    F: OrderedField + Integer + From<i128>,
{
    brick_beveled_core(size, bevel, false, true, true)
}

pub fn brick_beveled_bottom<F>(size: [i128; 3], bevel: [i128; 3]) -> BspTree3D<F>
where
    F: OrderedField + Integer + From<i128>,
{
    brick_beveled_core(size, bevel, false, false, true)
}

pub fn brick_beveled_top<F>(size: [i128; 3], bevel: [i128; 3]) -> BspTree3D<F>
where
    F: OrderedField + Integer + From<i128>,
{
    brick_beveled_core(size, bevel, false, true, false)
}

pub fn brick_beveled_sides<F>(size: [i128; 3], bevel: [i128; 3]) -> BspTree3D<F>
where
    F: OrderedField + Integer + From<i128>,
{
    brick_beveled_core(size, bevel, true, false, false)
}

/// brick centerd in x, y direction, bottom at z = 0
pub fn brick_beveled_core<F>(
    size: [i128; 3],
    bevel: [i128; 3],
    side_bevel: bool,
    top_bevel: bool,
    bottom_bevel: bool,
) -> BspTree3D<F>
where
    F: OrderedField + Integer + From<i128>,
{
    let rx = size[0] / 2;
    let ry = size[1] / 2;
    let h = size[2];

    let cap: Vec<_> =
        super::brushes_2d::aa_square_points(vec2(0.0, 0.0), (rx - bevel[0]) as f64, (ry - bevel[1]) as f64)
            .map(|v| v.with_w(1.0))
            .collect();

    let body: Vec<_> = if side_bevel {
        super::brushes_2d::aa_square_beveled_points(
            vec2(0.0, 0.0),
            rx as f64,
            ry as f64,
            bevel[0] as f64,
            bevel[1] as f64,
        )
        .map(|v| v.with_w(1.0))
        .collect()
    } else {
        super::brushes_2d::aa_square_points(vec2(0.0, 0.0), rx as f64, ry as f64)
            .map(|v| v.with_w(1.0))
            .collect()
    };

    let profiles = vec![
        (vec3(0.0, 0.0, 0.0), cap.clone()),
        (
            vec3(0.0, 0.0, (if bottom_bevel { bevel[2] } else { 0 }) as f64),
            body.clone(),
        ),
        (vec3(0.0, 0.0, (h - if top_bevel { bevel[2] } else { 0 }) as f64), body),
        (vec3(0.0, 0.0, h as f64), cap),
    ];

    super::sweep_multi_profile_curve(
        F::from(R_BB),
        &profiles,
        vec3(0.0, 0.0, 1.0),
        vec3(0.0, 0.0, 1.0),
        false,
    )
    .0
}

pub fn countoured_slabs<F>(
    contour_x: &[Vec2<f64>],
    contour_y: &[Vec2<f64>],
    ts: &[f64],
    h: i128,
    start_end_offset: i128,
) -> BspTree3D<F>
where
    F: OrderedField + Integer + From<i128>,
{
    let mut zs = vec![0];
    zs.extend(
        ts.into_iter()
            .map(|t| lerp(start_end_offset as f64, (h - start_end_offset) as f64, *t) as i128),
    );
    zs.push(h);

    let mut bsps: Vec<_> = zs
        .windows(2)
        .map(|window| {
            let z_0 = window[0];
            let z_1 = window[1];
            let rx = sampling::value_at(contour_x, z_0 as f64);
            let ry = sampling::value_at(contour_y, z_0 as f64);
            let mut bsp = brick([(rx * 2.0) as i128, (ry * 2.0) as i128, z_1 - z_0]);
            bsp.translate([0, 0, z_0]);
            bsp
        })
        .collect();

    let mut bsp = bsps.pop().unwrap();

    for other in bsps {
        bsp.union(other);
    }

    bsp
}

//
pub fn bsp_tree_edges_filtered<F>(
    bsp: &BspTree3D<F>,
    min_edge_length: f64,
    max_edge_interior_angle: f64,
) -> Vec<([Point3D<F>; 2], [Plane3D<F>; 2])>
where
    F: OrderedField + Integer + From<i128> + ToPrimitive + ToBigInt,
{
    bsp.edges()
        .into_iter()
        .filter_map(|([a, b], [face_a, face_b])| {
            if face_a == face_b {
                return None;
            }

            let a_f64 = a.to_vec3_f64();
            let b_f64 = b.to_vec3_f64();

            if (a_f64 - b_f64).norm() <= min_edge_length {
                return None;
            }

            let n_a = face_a.normal_vector_f64();
            let n_b = face_b.normal_vector_f64();

            let edge_direction = (b_f64 - a_f64).normalize();
            let face_normal_angle = n_a.cross(n_b).dot(edge_direction).atan2(n_a.dot(n_b)); // signed angle between plane normals; TODO: check if this is correct...
            let edge_interior_angle =
                std::f64::consts::TAU - (face_normal_angle + std::f64::consts::PI) % std::f64::consts::TAU; // interior angle between edge faces

            if edge_interior_angle <= max_edge_interior_angle {
                return Some(([a, b], [face_a, face_b]));
            } else {
                return None;
            }
        })
        .collect()
}

pub fn brick_clipped<F>(size: [i128; 3], clip_depth: i128, rng: &mut impl rand::Rng) -> BspTree3D<F>
where
    F: OrderedField + Integer + From<i128> + ToPrimitive + ToBigInt,
{
    let convert = |v: Vec3<f64>| Vec3::<F>::new(v.coefs.map(|coef| F::from((coef * 1.0).round() as i128)));

    let mut base = brick(size);
    for (point, face_planes) in base.verts() {
        let pos_f64 = point.to_vec3_f64();
        let plane_normals: Vec<_> = face_planes
            .iter()
            .map(|plane| plane.normal_vector_f64().normalize())
            .collect();
        let corner_normal = plane_normals.iter().fold(Vec3::zero(), |acc, v| acc + v).normalize();
        let cut_plane = Plane3D::from_n_and_r0(
            convert(corner_normal * 1000.0),
            convert(pos_f64 - corner_normal * clip_depth as f64),
        );
        base.cut(cut_plane);
    }

    base
}

pub fn brick_notched<F>(
    size: [i128; 3],
    notch_size: [i128; 2],
    min_edge_length: f64,
    max_edge_interior_angle: f64,
    notch_min_distance: f64,
    n_samples: usize,
    rng: &mut impl rand::Rng,
) -> BspTree3D<F>
where
    F: OrderedField + Integer + From<i128> + ToPrimitive + ToBigInt,
{
    let mut base = brick_clipped(size, notch_size[0], rng);

    let edges = bsp_tree_edges_filtered(&base, min_edge_length, max_edge_interior_angle);
    let edges_f64: Vec<_> = edges
        .iter()
        .map(|([a, b], _)| [a.to_vec3_f64(), b.to_vec3_f64()])
        .collect();

    let penetration_depth = notch_size[0] as f64;
    let width = notch_size[1] as f64;
    let notch_builder = NotchBuilder {
        penetration_depth,
        penetration_depth_jitter: penetration_depth / 2.0,
        width,
        width_jitter: width / 2.0,
        skew_jitter: penetration_depth,
    };

    let notch_samples =
        sampling::random_points_on_segments_with_min_distance(&edges_f64, notch_min_distance, n_samples, rng);

    for (pos, edge_id) in notch_samples {
        let ([a, b], [face_a, face_b]) = &edges[edge_id];
        let n_a = face_a.normal_vector_f64();
        let n_b = face_b.normal_vector_f64();
        let notch = notch_builder.build::<F>(pos, (b.to_vec3_f64() - a.to_vec3_f64()).normalize(), n_a, n_b, rng);
        base.subtract(notch);
    }

    base
}

/*
/// bevel defines distance on face-plane of new edge from original edge
pub fn brick_single_beveled_filtered<F>(
    rx: i128,
    ry: i128,
    rz: i128,
    bevel: i128,
    edge_bevel_filter: impl Fn(&[i128; 3]) -> bool,
    corner_bevel_filter: impl Fn(&[i128; 3]) -> bool,
) -> BspTree3D<F>
where
    F: OrderedField + From<i128>,
{
    let mut base = aa_box_centered::<F>(rx, ry, rz);
    let r_vec = vec3(F::from(rx), F::from(ry), F::from(rz));

    for [nx, ny, nz] in brick_edge_normals().into_iter().filter(&edge_bevel_filter) {
        let edge_normal = vec3(F::from(nx), F::from(ny), F::from(nz));
        let mut r0 = edge_normal.clone() * r_vec.clone();
        if r0.x() != &F::zero() {
            r0 -= edge_normal.clone() * vec3(F::from(bevel), F::zero(), F::zero());
        } else {
            r0 -= edge_normal.clone() * vec3(F::zero(), F::from(bevel), F::zero());
        }
        let cut_plane = Plane3D::from_n_and_r0(edge_normal, r0);
        base.cut(Plane3D::<F>::from(cut_plane));
    }

    for [nx, ny, nz] in brick_corner_normals().into_iter().filter(&corner_bevel_filter) {
        let corner_normal = vec3(F::from(nx), F::from(ny), F::from(nz));
        let mut r0 = corner_normal.clone() * r_vec.clone();
        r0 -= corner_normal.clone() * vec3(F::from(bevel), F::from(bevel), F::zero());

        let cut_plane = Plane3D::from_n_and_r0(corner_normal, r0);
        base.cut(cut_plane);
    }

    base
}
*/
