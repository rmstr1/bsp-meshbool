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

use crate::bsp_tree::BspTree;
use crate::plane::Plane;
use crate::polymesh::PolyMesh;
use gmath::vec3::{vec3, Vec3};
use gmath::vec4::ProjVec4;
use rand::prelude::*;

fn main() {
    let mut rng = thread_rng();

    // test boxes..
    {
        let mut bsp_a = brushes::aa_box(50, 50, 50);
        let mut bsp_b = brushes::aa_box(40, 40, 40);

        let mut bsp_c = bsp_b.clone();

        bsp_b.translate(0, -30, -60);
        bsp_c.translate(0, 30, 60);

        bsp_a.union(bsp_c);
        bsp_a.subtract(bsp_b);

        let mut a_mesh = PolyMesh::from_bsp_tree(&bsp_a);
        let _ = a_mesh.save_to_obj_y_up("./meshes", "a_mesh_unsimplified", 1.0 / 100.0);
        let remove_count = a_mesh.simplify();
        dbg!(remove_count);
        let _ = a_mesh.save_to_obj_y_up("./meshes", "a_mesh", 1.0 / 100.0);
    }

    {
        let brush_bsptree = brushes::random_concave(400.0, 50, &mut rng);

        let mut tree_3 = brush_bsptree.clone();
        let mut tree_4 = brush_bsptree.clone();

        tree_3.translate(-250, 250, 0);
        tree_4.translate(250, 250, 0);

        let mut carved_bsptree = brush_bsptree.clone();
        carved_bsptree.subtract(tree_3.clone()); // NOTE: union is problematic atm for polygon connectivity
        carved_bsptree.subtract(tree_4.clone()); // NOTE: union is problematic atm for polygon connectivity

        println!("carved_bsptree finished!~~~");
        // ==============================
        let mut union_bsptree = brush_bsptree.clone();
        union_bsptree.union(tree_3.clone()); // NOTE: union is problematic atm for polygon connectivity

        println!("union_bsptree finished!~~~");
        // ==============================

        dbg!(brush_bsptree.size());
        dbg!(carved_bsptree.size());
        dbg!(union_bsptree.size());

        println!("===================== generate carved_mesh... ===================== ");
        //carved_bsptree.merge_suboptimal_nodes();
        let mut carved_mesh = PolyMesh::from_bsp_tree(&carved_bsptree);
        println!("carved_mesh generated!");
        let _ = carved_mesh.save_to_obj_y_up("./meshes", "carved_mesh_unsimplified", 1.0 / 100.0);
        println!("carved_mesh_unsimplified saved!~~~");
        println!("simplify carved_mesh...!");
        let remove_count = carved_mesh.simplify();
        dbg!(remove_count);
        let _ = carved_mesh.save_to_obj_y_up("./meshes", "carved_mesh", 1.0 / 100.0);
        println!("carved_mesh saved!~~~");

        println!("=====================  generate union_mesh... ===================== ");
        //union_bsptree.merge_suboptimal_nodes();
        let mut union_mesh = PolyMesh::from_bsp_tree(&union_bsptree);
        println!("union_mesh generated!");
        let _ = union_mesh.save_to_obj_y_up("./meshes", "union_mesh_unsimplified", 1.0 / 100.0);
        println!("union_mesh_unsimplified saved!~~~");
        println!("simplify union_mesh...!");
        let remove_count = union_mesh.simplify();
        dbg!(remove_count);
        let _ = union_mesh.save_to_obj_y_up("./meshes", "union_mesh", 1.0 / 100.0);
        println!("union_mesh saved!~~~");
    }

    // test hole punching..
    {
        println!("===================== generate square_mesh... ===================== ");
        let mut square_bsp_tree = brushes::aa_box(100, 100, 100);

        let dir_z = Vec3::new([0.0, 0.0, 1.0]);
        let dir_x = Vec3::new([1.0, 0.0, 0.0]);
        //let mut brush_bsptree = brushes::cylinder(dir_z, dir_x, 20.0, 700.0, 20);
        let mut brush_bsptree = brushes::round_arch(20, 80, 700, 5);

        brush_bsptree.translate(0, 0, 0);

        square_bsp_tree.subtract(brush_bsptree.clone());

        brush_bsptree.translate(0, -50, 0);
        square_bsp_tree.subtract(brush_bsptree.clone());

        brush_bsptree.translate(0, -50, 0);
        square_bsp_tree.subtract(brush_bsptree.clone());

        brush_bsptree.translate(0, 50 * 3, 0);
        square_bsp_tree.subtract(brush_bsptree.clone());

        brush_bsptree.translate(0, 50, 0);
        square_bsp_tree.subtract(brush_bsptree.clone());

        // swap xy
        brush_bsptree.rotate_x_onto_y();
        square_bsp_tree.subtract(brush_bsptree.clone());

        brush_bsptree.translate(50, 0, 0);
        square_bsp_tree.subtract(brush_bsptree.clone());

        brush_bsptree.translate(50, 0, 0);
        square_bsp_tree.subtract(brush_bsptree.clone());

        brush_bsptree.translate(50, 0, 0);
        square_bsp_tree.subtract(brush_bsptree.clone());

        brush_bsptree.translate(50, 0, 0);
        square_bsp_tree.subtract(brush_bsptree.clone());

        dbg!("generating polymesh");
        let mut square_mesh = PolyMesh::from_bsp_tree(&square_bsp_tree);
        let _ = square_mesh.save_to_obj_y_up("./meshes", "square_mesh_unsimplified", 1.0 / 100.0);
        dbg!("simplifying");
        square_mesh.simplify();
        let _ = square_mesh.save_to_obj_y_up("./meshes", "square_mesh", 1.0 / 100.0);
        println!("square_mesh saved!~~~");
    }
}
