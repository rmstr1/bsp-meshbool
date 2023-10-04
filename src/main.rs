#![feature(generic_const_exprs)]
#![allow(dead_code)]

mod brushes;
/// Based on:
/// Fast Exact Booleans for Iterated CSG using Octree-Embedded BSPs
/// https://arxiv.org/abs/2103.02486
/// https://www.graphics.rwth-aachen.de/media/papers/339/ember_exact_mesh_booleans_via_efficient_and_robust_local_arrangements.pdf
/// http://www.gilbertbernstein.org/resources/booleans2009.pdf
///
/// NOTES: simplifying leafs after boolean ops not done at the moment so we can extract the correct boundary polygin connectivity.
mod bsp_tree;
mod convex_shape;
mod linalg;
mod plane;
mod point;
mod polymesh;
mod sorted_tuple;
mod tree_traversal;
mod util;

use crate::bsp_tree::BspTree;
use crate::plane::Plane;
use crate::point::Point;
use crate::polymesh::PolyMesh;
use gmath::clif::Clif;
use gmath::vec3::{vec3, Vec3};
use gmath::vec4::ProjVec4;
use rand::prelude::*;

fn main() {
    let mut rng = thread_rng();

    let unit_length: f64 = 100.0;

    dbg!(Plane::<i128>::X_ID);
    dbg!(Plane::<i128>::Y_ID);
    dbg!(Plane::<i128>::Z_ID);
    dbg!(Plane::<i128>::W_ID);

    // test stuff;
    pub fn test_old_plane_coefs(n: Vec3<i128>, r0: Vec3<i128>) -> [i128; 4] {
        let w = -(n.x() * r0.x() + n.y() * r0.y() + n.z() * r0.z()); // w = -(n dot r0);
        [n.x(), n.y(), n.z(), w]
    }

    let origin = vec3::<i128>(0, 0, 0);
    let x = vec3::<i128>(1, 0, 0);
    let y = vec3::<i128>(0, 1, 0);
    let z = vec3::<i128>(0, 0, 1);

    let origin_proj = ProjVec4::<i128>::new([0, 0, 0, 1]);
    let x_proj = ProjVec4::<i128>::new([1, 0, 0, 1]);
    let y_proj = ProjVec4::<i128>::new([0, 1, 0, 1]);
    let z_proj = ProjVec4::<i128>::new([0, 0, 1, 1]);

    let x_pt = Point::<i128>::new(1, 0, 0, 1);
    let neg_x_pt = Point::<i128>::new(-1, 0, 0, 1);
    let y_pt = Point::<i128>::new(0, 1, 0, 1);
    let neg_y_pt = Point::<i128>::new(0, -1, 0, 1);
    let z_pt = Point::<i128>::new(0, 0, 1, 1);
    let neg_z_pt = Point::<i128>::new(0, 0, -1, 1);

    let x_plane = Plane::from_n_and_r0(x, origin);
    let x_plane_2 = z_proj.wedge(origin_proj).wedge(y_proj);

    dbg!(x_plane.inner.left_complement());
    dbg!(x_plane_2.left_complement());

    dbg!(test_old_plane_coefs(x, origin));
    dbg!(x_pt.classify(&x_plane));
    dbg!(neg_x_pt.classify(&x_plane));
    dbg!(y_pt.classify(&x_plane));
    dbg!(neg_y_pt.classify(&x_plane));
    dbg!(z_pt.classify(&x_plane));
    dbg!(neg_z_pt.classify(&x_plane));

    let y_plane = Plane::from_n_and_r0(y, origin);
    let y_plane_2 = x_proj.wedge(origin_proj).wedge(z_proj);

    dbg!(test_old_plane_coefs(y, origin));
    dbg!(y_plane.inner.left_complement());
    dbg!(y_plane_2.left_complement());

    dbg!(x_pt.classify(&y_plane));
    dbg!(neg_x_pt.classify(&y_plane));
    dbg!(y_pt.classify(&y_plane));
    dbg!(neg_y_pt.classify(&y_plane));
    dbg!(z_pt.classify(&y_plane));
    dbg!(neg_z_pt.classify(&y_plane));

    let z_plane = Plane::from_n_and_r0(z, origin);
    let z_plane_2 = y_proj.wedge(origin_proj).wedge(x_proj);

    dbg!(test_old_plane_coefs(z, origin));
    dbg!(z_plane.inner.left_complement());
    dbg!(z_plane_2.left_complement());

    dbg!(x_pt.classify(&z_plane));
    dbg!(neg_x_pt.classify(&z_plane));
    dbg!(y_pt.classify(&z_plane));
    dbg!(neg_y_pt.classify(&z_plane));
    dbg!(z_pt.classify(&z_plane));
    dbg!(neg_z_pt.classify(&z_plane));
    // test boxes..
    {
        println!("===================== generate test mesh ===================== ");
        let mut bsp = brushes::aa_box(50, 50, 50);
        let mut brush_1 = brushes::aa_box(40, 40, 40);
        let mut brush_2 = brush_1.clone();

        brush_1.translate(0, -20, -10);
        brush_2.translate(0, 30, 50);
        //
        bsp.union(brush_2);
        bsp.subtract(brush_1);

        let mut a_mesh = PolyMesh::from_bsp_tree(&bsp);
        let _ = a_mesh.save_to_obj_y_up("./meshes", "test_mesh_unsimplified", 1.0 / unit_length);
        a_mesh.simplify();
        let _ = a_mesh.save_to_obj_y_up("./meshes", "test_mesh", 1.0 / unit_length);
    }

    // test rebuild..
    {
        let (verts_f64, faces) = util::obj_y_up_to_facelist_z_up("./meshes/test_mesh_unsimplified.obj");
        //let (verts_f64, faces) = util::obj_y_up_to_facelist_z_up("./meshes/square_mesh.obj"); // TODO: crashes for square_mesh
        let unit_length = unit_length;
        let verts: Vec<_> = verts_f64
            .into_iter()
            .map(|vert| {
                let v_scaled = vert * unit_length;
                vec3::<i128>(v_scaled.x() as i128, v_scaled.y() as i128, v_scaled.z() as i128)
            })
            .collect();

        let mut bsp = BspTree::new(1000);
        // TODO: randomize order
        for face in faces.into_iter() {
            assert!(face.len() > 2);
            let points: Vec<_> = face.into_iter().map(|vert_id| verts[vert_id]).collect();
            let normal = (points[1] - points[0]).cross(points[2] - points[1]);
            if normal.x() == 0 && normal.y() == 0 && normal.z() == 0 {
                //ignore colinear face
                continue;
            }
            let plane = Plane::from_n_and_r0(normal, points[0]);
            let pts: Vec<_> = points
                .into_iter()
                .map(|point| Point::new(point.x(), point.y(), point.z(), 1))
                .collect();
            bsp.insert_polygon(&pts, plane);
        }

        let mut rebuilt_mesh = PolyMesh::from_bsp_tree(&bsp);
        let _ = rebuilt_mesh.save_to_obj_y_up("./meshes", "rebuilt_mesh_unsimplified", 1.0 / unit_length);
        rebuilt_mesh.simplify();
        let _ = rebuilt_mesh.save_to_obj_y_up("./meshes", "rebuilt_mesh", 1.0 / unit_length);
    }

    /*
    // test hole punching..
    {
        println!("===================== generate square_mesh... ===================== ");
        let mut bsp = brushes::aa_box(100, 100, 100);

        let dir_z = Vec3::new([0.0, 0.0, 1.0]);
        let dir_x = Vec3::new([1.0, 0.0, 0.0]);
        //let mut brush_bsptree = brushes::cylinder(dir_z, dir_x, 20.0, 700.0, 20);
        let mut brush = brushes::round_arch(20, 80, 700, 5);

        brush.translate(0, 0, 0);

        bsp.subtract(brush.clone());

        brush.translate(0, -50, 0);
        bsp.subtract(brush.clone());

        brush.translate(0, -50, 0);
        bsp.subtract(brush.clone());

        brush.translate(0, 50 * 3, 0);
        bsp.subtract(brush.clone());

        brush.translate(0, 50, 0);
        bsp.subtract(brush.clone());

        // rotate
        brush.rotate_x_onto_y();
        bsp.subtract(brush.clone());

        brush.translate(50, 0, 0);
        bsp.subtract(brush.clone());

        brush.translate(50, 0, 0);
        bsp.subtract(brush.clone());

        brush.translate(50, 0, 0);
        bsp.subtract(brush.clone());

        brush.translate(50, 0, 0);
        bsp.subtract(brush.clone());

        dbg!("generating polymesh");
        let mut square_mesh = PolyMesh::from_bsp_tree(&bsp);
        let _ = square_mesh.save_to_obj_y_up("./meshes", "square_mesh_unsimplified", 1.0 / unit_length);
        dbg!("simplifying");
        square_mesh.simplify();
        let _ = square_mesh.save_to_obj_y_up("./meshes", "square_mesh", 1.0 / unit_length);
        println!("square_mesh saved!~~~");
    }
    */
}
