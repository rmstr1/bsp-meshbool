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
use crate::polymesh::PolyMesh;
use gmath::vec3::{vec3, Vec3};
use gmath::vec4::ProjVec4;
use rand::prelude::*;

fn main() {
    let mut rng = thread_rng();

    let (verts, faces) = util::obj_to_facelist("./meshes/test_mesh_unsimplified.obj");
    dbg!(verts, faces);

    // test boxes..
    /*{
        println!("===================== generate test mesh ===================== ");
        let mut bsp = brushes::aa_box(50, 50, 50);
        let mut brush_1 = brushes::aa_box(40, 40, 40);
        let mut brush_2 = brush_1.clone();

        brush_1.translate(0, -30, -60);
        brush_2.translate(0, 30, 60);

        bsp.union(brush_2);
        bsp.subtract(brush_1);

        let mut a_mesh = PolyMesh::from_bsp_tree(&bsp);
        let _ = a_mesh.save_to_obj_y_up("./meshes", "test_mesh_unsimplified", 1.0 / 100.0);
        a_mesh.simplify();
        let _ = a_mesh.save_to_obj_y_up("./meshes", "test_mesh", 1.0 / 100.0);
    }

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
        let _ = square_mesh.save_to_obj_y_up("./meshes", "square_mesh_unsimplified", 1.0 / 100.0);
        dbg!("simplifying");
        square_mesh.simplify();
        let _ = square_mesh.save_to_obj_y_up("./meshes", "square_mesh", 1.0 / 100.0);
        println!("square_mesh saved!~~~");
    }*/
}
