#![feature(generic_const_exprs)]
#![allow(dead_code)]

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
use gmath::vec3::Vec3;
use rand::prelude::*;

/// generate random Vec3 uniformly distributed on teh surface of the unit sphere
pub fn random_direction(rng: &mut ThreadRng) -> Vec3<f64> {
    //let mut rng = rand::thread_rng();
    let u = 2.0 * rng.gen::<f64>() - 1.0;
    let phi = 2.0 * std::f64::consts::PI * rng.gen::<f64>();
    let x = (1.0 - u * u).sqrt() * phi.cos();
    let y = (1.0 - u * u).sqrt() * phi.sin();
    let z = u;
    Vec3::new([x, y, z])
}

fn main() {
    let mut rng = thread_rng();

    // test boxes..
    {
        let box_a_planes: Vec<_> = convex_shape::ConvexShape::bounding_box(5, 5)
            .planes()
            .copied()
            .collect();
        let box_b_planes: Vec<_> = convex_shape::ConvexShape::bounding_box(4, 10 + 2)
            .planes()
            .copied()
            .collect();

        let mut bsp_a = BspTree::<i128>::new(50);
        for split_plane in box_a_planes {
            bsp_a.cut(split_plane);
        }

        let mut bsp_b = BspTree::<i128>::new(50);
        for split_plane in box_b_planes {
            bsp_b.cut(split_plane);
        }

        bsp_a.subtract(bsp_b);

        let mut a_mesh = PolyMesh::from_bsp_tree(&bsp_a);
        let _ = a_mesh.save_to_obj("./meshes", "a_mesh_unsimplified");
        let remove_count = a_mesh.simplify();
        dbg!(remove_count);
        let _ = a_mesh.save_to_obj("./meshes", "a_mesh");
    }

    {
        // tree 1
        let mut carved_bsptree = BspTree::<i128>::new(50);
        let split_plane = Plane::from_n_and_r0((1, 1, 1), (0, 0, 0));
        carved_bsptree.cut(split_plane);
        let split_plane = Plane::from_n_and_r0((12, 1, 0), (-25, 0, 0));
        carved_bsptree.cut(split_plane);

        // tree 2
        let mut brush_bsptree = BspTree::<i128>::new(100);
        let r = 40.0;
        for _ in 0..200 {
            let dir = random_direction(&mut rng);
            let p = dir * r;
            let split_plane = Plane::from_n_and_r0_vec3(dir * 100.0, p);
            brush_bsptree.cut(split_plane);
        }
        println!("brush_bsptree finished!~~~");

        let mut carved_bsptree = brush_bsptree.clone();
        carved_bsptree.translate(0, 30, 0);

        // === boolean operations
        // problematic when pruning during merge
        carved_bsptree.negate();
        carved_bsptree.intersect(brush_bsptree.clone());
        //carved_bsptree.union(brush_bsptree.clone());
        // ---

        let mut tree_3 = brush_bsptree.clone();
        tree_3.translate(15, 15, 0);
        carved_bsptree.union(tree_3.clone());

        let mut tree_3 = brush_bsptree.clone();
        tree_3.translate(-15, -15, 0);
        carved_bsptree.subtract(tree_3.clone());

        println!("carved_bsptree finished!~~~");
        // ==============================

        dbg!(brush_bsptree.size());
        dbg!(carved_bsptree.size());

        // save to obj
        println!("generate brush_mesh...");
        //brush_bsptree.merge_suboptimal_nodes();
        let mut brush_mesh = PolyMesh::from_bsp_tree(&brush_bsptree);
        let _ = brush_mesh.save_to_obj("./meshes", "brush_mesh_unsimplified");
        println!("brush_mesh_unsimplified saved!~~~");
        println!("simplify brush_mesh...!");
        let remove_count = brush_mesh.simplify();
        dbg!(remove_count);
        let _ = brush_mesh.save_to_obj("./meshes", "brush_mesh");
        println!("brush_mesh saved!~~~");

        println!("generate carved_mesh...");
        //carved_bsptree.merge_suboptimal_nodes();
        let mut carved_mesh = PolyMesh::from_bsp_tree(&carved_bsptree);
        println!("carved_mesh generated!");
        let _ = carved_mesh.save_to_obj("./meshes", "carved_mesh_unsimplified");
        println!("carved_mesh_unsimplified saved!~~~");
        println!("simplify carved_mesh...!");
        let remove_count = carved_mesh.simplify();
        dbg!(remove_count);
        let _ = carved_mesh.save_to_obj("./meshes", "carved_mesh");
        println!("carved_mesh saved!~~~");
    }
}
