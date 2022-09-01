#![allow(dead_code)] //TODO: rm
/// Based on:
/// Fast Exact Booleans for Iterated CSG using Octree-Embedded BSPs
/// https://arxiv.org/abs/2103.02486
mod bsp_tree;
mod convex_shape;
mod graph_traversal;
mod hom_point;
mod indexed_tree_traversal;
mod linalg;
mod plane;
mod polymesh;
mod sorted_tuple;
mod tree_traversal;
mod vec3;

use crate::bsp_tree::BspTree;
use crate::convex_shape::{ConvexShape, SplitResult};
use crate::plane::Plane;
use crate::vec3::Vec3;
use rand::prelude::*;

fn main() {
    let mut rng = thread_rng();

    let mut tree_1 = BspTree::<i128>::new(50);
    let split_plane = Plane::new_n_r0((1, 1, 1), (0, 0, 0));
    tree_1.cut(split_plane);

    //let split_plane = Plane::new_n_r0((1, 0, 0), (0, 0, 0)); // TODO: usually? problematic!!
    //
    let split_plane = Plane::new_n_r0((1, 0, 0), (20, 0, 0)); // TODO: sometimes? problematic
    tree_1.cut(split_plane);

    let mut tree_2 = BspTree::<i128>::new(50);

    let split_plane = Plane::new(101, 235, 966, -52000);
    tree_2.cut(split_plane);

    let r = 52.0;
    for _ in 0..100 {
        let dir = Vec3::random_direction(&mut rng);
        let p = dir * r;
        let split_plane = Plane::new_n_r0_vec3(dir * 100.0, p);
        tree_2.cut(split_plane);
    }
    println!("tree_2 finished!~~~");
    //tree_2.translate(0, 10, 0);
    dbg!(tree_2.size());

    tree_1.subtract(tree_2.clone());
    println!("subtract!~~~");
    dbg!(tree_1.size());
    //
    let mesh_1 = tree_1.to_poly_mesh();
    let _ = mesh_1.save_to_obj("./meshes", "tree_1");
    println!("mesh_1 saved!~~~");
    //
    tree_1.merge_suboptimal_nodes();
    let mesh_1_msn = tree_1.to_poly_mesh();
    let _ = mesh_1_msn.save_to_obj("./meshes", "tree_1_msn");
    println!("mesh_1_msn saved!~~~");

    //let split_plane = Plane::new_n_r0((1, 0, 0), (0, 0, 0)); // TODO: sometimes? problematic
    //tree_2.cut(split_plane);

    tree_2.merge_suboptimal_nodes();
    let mesh_2 = tree_2.to_poly_mesh();
    let _ = mesh_2.save_to_obj("./meshes", "tree_2");
    println!("mesh_2 saved!~~~");

    // TODO: some faces still missing! => rework splitting at contact_points
    /*
    let mut cs = ConvexShape::<i64>::new(50, -50);
    let r = 50.0;
    for _ in 0..1000 {
        let dir = Vec3::random_direction(&mut rng);
        let p = dir * r;
        let split_plane = Plane::new_n_r0_vec3(dir * 1000.0, p);
        cs = cs.split(split_plane).unwrap_back();
    }

    println!("finished splittin~~~");
    dbg!(cs.n_points());
    dbg!(cs.n_planes());

    let mut mesh = polymesh::PolyMesh::new();
    mesh.add_shape(&cs);
    let _ = mesh.save_to_obj("./meshes", "test_1");
    println!("mesh saved!~~~");

    */

    //let mut tree = BspTree::new();
    //tree.cut(Plane::new(0, 0, 1, 1));
    //tree.cut(Plane::new(0, 1, 0, 1));
    //tree.cut(Plane::new(1, 0, 0, 1));
    //let mut tree2 = tree.clone();
    //tree2.negate();
    //
    //tree.union(tree2);
    //dbg!(&tree);
    //dbg!(tree.size());
}
