#![allow(dead_code)] //TODO: rm
/// Based on:
/// Fast Exact Booleans for Iterated CSG using Octree-Embedded BSPs
/// https://arxiv.org/abs/2103.02486
mod bsp_tree;
mod convex_shape;
mod hom_point;
mod indexed_tree_traversal;
mod linalg;
mod plane;
mod polymesh;
mod sorted_tuple;
mod vec3;

use crate::bsp_tree::BspTree;
use crate::plane::Plane;
use crate::vec3::Vec3;
use rand::prelude::*;

fn main() {
    let mut rng = thread_rng();

    // tree 1
    let mut tree_1 = BspTree::<i128>::new(50);
    let split_plane = Plane::new_n_r0((1, 1, 1), (0, 0, 0));
    tree_1.cut(split_plane);
    let split_plane = Plane::new_n_r0((12, 1, 0), (-25, 0, 0));
    tree_1.cut(split_plane);

    // tree 2
    let mut tree_2 = BspTree::<i128>::new(100);
    let r = 40.0;
    for _ in 0..200 {
        let dir = Vec3::random_direction(&mut rng);
        let p = dir * r;
        let split_plane = Plane::new_n_r0_vec3(dir * 100.0, p);
        tree_2.cut(split_plane);
    }
    println!("tree_2 finished!~~~");

    let mut tree_1 = tree_2.clone();
    tree_1.translate(0, 30, 0);

    // === boolean operations

    // ---
    // problematic when pruning during merge
    tree_1.negate();
    tree_1.intersect(tree_2.clone());
    // ---

    //tree_1.union(tree_2.clone());
    let mut tree_3 = tree_2.clone();
    tree_3.translate(15, 15, 0);
    tree_1.union(tree_3.clone());

    //tree_1.union(tree_2.clone());
    let mut tree_3 = tree_2.clone();
    tree_3.translate(-15, -15, 0);
    tree_1.subtract(tree_3.clone());

    // TODO: ops on negated tree dont work properly
    // TODO: union op does not work correctly
    println!("boolean ops finished!~~~");
    // ===

    dbg!(tree_1.size());
    dbg!(tree_2.size());

    // save to obj
    //tree_1.merge_suboptimal_nodes();
    let mesh_1 = tree_1.to_poly_mesh();
    let _ = mesh_1.save_to_obj("./meshes", "tree_1");
    println!("mesh_1 saved!~~~");

    //tree_2.merge_suboptimal_nodes();
    let mesh_2 = tree_2.to_poly_mesh();
    let _ = mesh_2.save_to_obj("./meshes", "tree_2");
    println!("mesh_2 saved!~~~");
}
