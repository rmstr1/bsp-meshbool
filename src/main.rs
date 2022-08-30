#![allow(dead_code)] //TODO: rm
mod bsp_tree;
mod commutative_tuple;
mod convex_shape;
mod graph_traversal;
mod hom_point;
mod indexed_tree_traversal;
mod linalg;
mod plane;
mod polymesh;
mod tree_traversal;
mod vec3;

use crate::bsp_tree::BspTree;
use crate::convex_shape::{ConvexShape, SplitResult};
use crate::plane::Plane;

fn main() {
    let cs = ConvexShape::<i64>::new(50, -50);

    let split_plane = Plane::new_n_r0((1, 1, 1), (0, 0, 0));
    let cs = cs.split(split_plane).unwrap_back();
    let split_plane = Plane::new_n_r0((0, 1, 1), (0, 25, 0));
    let cs = cs.split(split_plane).unwrap_back();

    let mut mesh = polymesh::PolyMesh::new();
    mesh.add_shape(&cs);
    let _ = mesh.save_obj("./meshes", "test_1");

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
