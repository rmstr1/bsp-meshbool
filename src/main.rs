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
    let cs = ConvexShape::<i64>::new(100, -50);

    let mut split_plane = Plane::new_n_r0((1, 1, 1), (0, 25, 10));
    split_plane.translate(10, -25, -10);
    split_plane.translate(-10, 50, 0);
    let split_result = cs.split(split_plane);

    let a = match split_result {
        SplitResult::Front(_) | SplitResult::Back(_) => {
            panic!()
        }
        SplitResult::Split(a, b) => {
            dbg!(a.n_points());
            dbg!(b.n_points());
            b
        }
    };

    let mut mesh = polymesh::PolyMesh::new();
    mesh.add_shape(&a);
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
