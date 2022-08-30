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
    let mut cs = ConvexShape::<i64>::new(50, -50);

    // splitting at same point multiple times:
    // let split_plane = Plane::new_n_r0((1, 1, 1), (0, 50, 0));
    // cs = cs.split(split_plane).unwrap_back();
    // let split_plane = Plane::new_n_r0((0, 1, 1), (0, 50, 0));
    // cs = cs.split(split_plane).unwrap_back();
    // ---

    //let split_plane = Plane::new_n_r0((0, 1, 1), (0, 25, 0));
    //cs = cs.split(split_plane).unwrap_back();

    // TODO: some faces still missing! => rework splitting at contact_points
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
