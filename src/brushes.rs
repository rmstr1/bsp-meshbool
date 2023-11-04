use crate::bsp::BspTree3D;
use crate::primitives_3d::Plane3D;
use gmath::vec3::{vec3, Vec3};

const R_BB: i128 = 1000;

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

pub fn random_concave(r: f64, n_planes: usize, rng: &mut impl rand::Rng) -> BspTree3D<i128> {
    let mut brush_bsptree = BspTree3D::<i128>::new(R_BB);
    for _ in 0..n_planes {
        let dir = random_direction(rng);

        let [x, y, z, w] = plane_coords_from_n_and_r0(dir * 1000.0, dir * r);
        let split_plane = Plane3D::from_projvec_coords(
            x.round() as i128,
            y.round() as i128,
            z.round() as i128,
            w.round() as i128,
        );

        brush_bsptree.cut(split_plane);
    }
    brush_bsptree
}

pub fn cylinder(axis: Vec3<f64>, start_vector: Vec3<f64>, r: f64, h: f64, n_planes: usize) -> BspTree3D<i128> {
    let up_vector = axis.cross(start_vector);

    let mut brush_bsptree = BspTree3D::<i128>::new(R_BB);

    let [x, y, z, w] = plane_coords_from_n_and_r0(axis * 1000.0, axis * h / 2.0);
    let [x_neg, y_neg, z_neg, w_neg] = plane_coords_from_n_and_r0(axis * -1000.0, axis * h / -2.0);

    brush_bsptree.cut(Plane3D::from_projvec_coords(
        x.round() as i128,
        y.round() as i128,
        z.round() as i128,
        w.round() as i128,
    ));
    brush_bsptree.cut(Plane3D::from_projvec_coords(
        x_neg.round() as i128,
        y_neg.round() as i128,
        z_neg.round() as i128,
        w_neg.round() as i128,
    ));

    for index in 0..n_planes {
        let phi = std::f64::consts::TAU * (index as f64 / n_planes as f64);
        let x = phi.cos();
        let y = phi.sin();

        let dir = start_vector * x + up_vector * y;

        let [x, y, z, w] = plane_coords_from_n_and_r0(dir * 1000.0, dir * r);
        let split_plane = Plane3D::from_projvec_coords(
            x.round() as i128,
            y.round() as i128,
            z.round() as i128,
            w.round() as i128,
        );

        brush_bsptree.cut(split_plane);
    }

    brush_bsptree
}

pub fn aa_box_centered(rx: i128, ry: i128, rz: i128) -> BspTree3D<i128> {
    let mut brush_bsptree = BspTree3D::<i128>::new(R_BB);

    for (normal, r) in [(vec3(1, 0, 0), rx), (vec3(0, 1, 0), ry), (vec3(0, 0, 1), rz)] {
        let split_plane = Plane3D::from_n_and_r0(normal, normal * r);
        brush_bsptree.cut(split_plane);
        let split_plane = Plane3D::from_n_and_r0(-normal, -normal * r);
        brush_bsptree.cut(split_plane);
    }

    brush_bsptree
}

pub fn aa_box(width: i128, depth: i128, height: i128) -> BspTree3D<i128> {
    let mut brush_bsptree = BspTree3D::<i128>::new(R_BB);

    for (normal, d) in [(vec3(1, 0, 0), width), (vec3(0, 1, 0), depth), (vec3(0, 0, 1), height)] {
        let split_plane = Plane3D::from_n_and_r0(-normal, vec3(0, 0, 0));
        brush_bsptree.cut(split_plane);
        let split_plane = Plane3D::from_n_and_r0(normal, normal * d);
        brush_bsptree.cut(split_plane);
    }

    brush_bsptree
}

// round arch with center at bottom
pub fn round_arch(r: i128, h: i128, thickness: i128, n_quarter_turn_planes: usize) -> BspTree3D<i128> {
    let mut cylinder = cylinder(
        vec3(1.0, 0.0, 0.0),
        vec3(0.0, 0.0, 1.0),
        r as f64,
        thickness as f64,
        n_quarter_turn_planes * 4,
    );
    cylinder.translate([0, 0, h - r]);

    let mut doorway = aa_box_centered(thickness / 2, r, (h - r) / 2);
    doorway.translate([0, 0, (h - r) / 2]);

    doorway.union(cylinder);

    doorway
}
