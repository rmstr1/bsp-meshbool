#![allow(dead_code)] //TODO: rm
mod bsp_tree;
mod hom_point;
mod hom_poly_mesh;
mod linalg;
mod plane;
mod point3;

use crate::bsp_tree::BspTree;
use crate::point3::Point3;

fn main() {
    println!("Hello, world!");
    let mut tree = BspTree::new();
    tree.cut(
        Point3::new(0, 0, 1),
        Point3::new(0, 1, 0),
        Point3::new(1, 0, 1),
    );
    tree.cut(
        Point3::new(1, 0, 1),
        Point3::new(1, 1, 0),
        Point3::new(1, 0, 1),
    );
    tree.cut(
        Point3::new(1, 0, 1),
        Point3::new(0, 1, 0),
        Point3::new(1, 1, 1),
    );
    let mut tree2 = tree.clone();
    tree2.negate();

    tree.union(tree2);
    dbg!(&tree);
    dbg!(tree.size());
}
