use crate::bsp_tree::BspTree;
use crate::plane::Plane;
use gmath::vec3::{vec3, Vec3};

const R_BB: i128 = 1000;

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

pub fn random_concave(r: f64, n_planes: usize, rng: &mut impl rand::Rng) -> BspTree<i128> {
    let mut brush_bsptree = BspTree::<i128>::new(R_BB);
    for _ in 0..n_planes {
        let dir = random_direction(rng);

        let n = Vec3::<i128>::new((dir * 1000.0).coefs.map(|coef| coef as i128));
        let r0 = Vec3::<i128>::new((dir * r).coefs.map(|coef| coef as i128));

        let split_plane = Plane::from_n_and_r0(n, r0);

        brush_bsptree.cut(split_plane);
    }
    brush_bsptree
}

pub fn cylinder(axis: Vec3<f64>, up_vector: Vec3<f64>, r: f64, h: f64, n_planes: usize) -> BspTree<i128> {
    let left_vector = axis.cross(up_vector);

    let mut brush_bsptree = BspTree::<i128>::new(R_BB);

    let n = Vec3::<i128>::new((axis * 1000.0).coefs.map(|coef| coef as i128));
    let r0 = Vec3::<i128>::new((axis * h / 2.0).coefs.map(|coef| coef as i128));

    brush_bsptree.cut(Plane::from_n_and_r0(n, r0));
    brush_bsptree.cut(Plane::from_n_and_r0(-n, -r0));

    for index in 0..n_planes {
        let phi = std::f64::consts::TAU * (index as f64 / n_planes as f64);
        let x = phi.cos();
        let y = phi.sin();

        let dir = up_vector * x + left_vector * y;

        let n = Vec3::<i128>::new((dir * 1000.0).coefs.map(|coef| coef as i128));
        let r0 = Vec3::<i128>::new((dir * r).coefs.map(|coef| coef as i128));

        let split_plane = Plane::from_n_and_r0(n, r0);
        brush_bsptree.cut(split_plane);
    }

    brush_bsptree
}

pub fn aa_box(rx: i128, ry: i128, rz: i128) -> BspTree<i128> {
    let mut brush_bsptree = BspTree::<i128>::new(R_BB);

    for (normal, r) in [(vec3(1, 0, 0), rx), (vec3(0, 1, 0), ry), (vec3(0, 0, 1), rz)] {
        let split_plane = Plane::from_n_and_r0(normal, normal * r);
        brush_bsptree.cut(split_plane);
        let split_plane = Plane::from_n_and_r0(-normal, -normal * r);
        brush_bsptree.cut(split_plane);
    }

    brush_bsptree
}

// round arch with center at bottom
pub fn round_arch(r: i128, h: i128, thickness: i128, n_quarter_turn_planes: usize) -> BspTree<i128> {
    let mut cylinder = cylinder(
        vec3(1.0, 0.0, 0.0),
        vec3(0.0, 0.0, 1.0),
        r as f64,
        thickness as f64,
        n_quarter_turn_planes * 4,
    );
    cylinder.translate(0, 0, h - r);

    let mut doorway = aa_box(thickness / 2, r, (h - r) / 2);
    doorway.translate(0, 0, (h - r) / 2);

    doorway.union(cylinder);

    doorway
}
