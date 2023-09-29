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
use gmath::vec4::ProjVec4;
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

    // sets clif
    {
        let px = point::Point::new(1, 0, 0, 1);
        let px_n = point::Point::new(-1, 0, 0, 1);
        let py = point::Point::new(0, 1, 0, 1);
        let py_n = point::Point::new(0, -1, 0, 1);
        let pz = point::Point::new(0, 0, 1, 1);
        let pz_n = point::Point::new(0, 0, -1, 1);
        /*dbg!(px.wedge(&py).wedge(&pz));
        dbg!(Plane::from_n_and_r0((1, 1, 1), (1, 0, 0)));
        dbg!(px_n.wedge(&py_n).wedge(&pz_n));
        dbg!(Plane::from_n_and_r0((-1, -1, -1), (-1, 0, 0)));
        dbg!(px.wedge(&py_n).wedge(&pz_n));
        dbg!(Plane::from_n_and_r0((1, -1, -1), (1, 0, 0)));
        dbg!(px.wedge(&py).wedge(&pz_n));
        dbg!(Plane::from_n_and_r0((1, 1, -1), (1, 0, 0)));*/

        /*let fx = Plane::from_n_and_r0((1, 0, 0), (0, 0, 0));
        dbg!(fx.perpendicular_plane_containing_points(&pz, &py));
        dbg!(fx.perpendicular_plane_containing_points(&py, &pz_n));
        dbg!(fx.perpendicular_plane_containing_points(&pz_n, &py_n));
        dbg!(fx.perpendicular_plane_containing_points(&py_n, &pz));

        let fy = Plane::from_n_and_r0((0, 1, 0), (0, 0, 0));
        dbg!(fy.perpendicular_plane_containing_points(&px, &pz));
        dbg!(fy.perpendicular_plane_containing_points(&pz, &px_n));
        dbg!(fy.perpendicular_plane_containing_points(&px_n, &pz_n));
        dbg!(fy.perpendicular_plane_containing_points(&pz_n, &px));

        let fz = Plane::from_n_and_r0((0, 0, 1), (0, 0, 0));
        dbg!(fz.perpendicular_plane_containing_points(&px, &py));
        dbg!(fz.perpendicular_plane_containing_points(&py, &px_n));
        dbg!(fz.perpendicular_plane_containing_points(&px_n, &py_n));
        dbg!(fz.perpendicular_plane_containing_points(&py_n, &px));*/
    }

    // test boxes..
    {
        let box_a_planes: Vec<_> = convex_shape::ConvexShape::bounding_box(50, 0)
            .plane_values()
            .copied()
            .collect();
        let box_b_planes: Vec<_> = convex_shape::ConvexShape::bounding_box(40, 0)
            .plane_values()
            .copied()
            .collect();

        let mut bsp_a = BspTree::<i128>::new(1000);
        for split_plane in box_a_planes {
            bsp_a.cut(split_plane);
        }

        let mut bsp_b = BspTree::<i128>::new(1000);
        for split_plane in box_b_planes {
            bsp_b.cut(split_plane);
        }

        let mut bsp_c = bsp_b.clone();

        bsp_b.translate(0, -30, -60);
        bsp_c.translate(0, 30, 60);

        bsp_a.union(bsp_c);
        bsp_a.subtract(bsp_b);

        let mut a_mesh = PolyMesh::from_bsp_tree(&bsp_a);
        let _ = a_mesh.save_to_obj("./meshes", "a_mesh_unsimplified", 1.0 / 100.0);
        let remove_count = a_mesh.simplify();
        dbg!(remove_count);
        let _ = a_mesh.save_to_obj("./meshes", "a_mesh", 1.0 / 100.0);
    }

    {
        let mut brush_bsptree = BspTree::<i128>::new(1000);
        let r = 400.0;
        for _ in 0..50 {
            let dir = random_direction(&mut rng);
            let p = dir * r;
            let split_plane = Plane::from_n_and_r0_vec3(dir * 1000.0, p);
            brush_bsptree.cut(split_plane);
        }
        println!("brush_bsptree finished!~~~");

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
        let _ = carved_mesh.save_to_obj("./meshes", "carved_mesh_unsimplified", 1.0 / 100.0);
        println!("carved_mesh_unsimplified saved!~~~");
        println!("simplify carved_mesh...!");
        let remove_count = carved_mesh.simplify();
        dbg!(remove_count);
        let _ = carved_mesh.save_to_obj("./meshes", "carved_mesh", 1.0 / 100.0);
        println!("carved_mesh saved!~~~");

        println!("=====================  generate union_mesh... ===================== ");
        //union_bsptree.merge_suboptimal_nodes();
        let mut union_mesh = PolyMesh::from_bsp_tree(&union_bsptree);
        println!("union_mesh generated!");
        let _ = union_mesh.save_to_obj("./meshes", "union_mesh_unsimplified", 1.0 / 100.0);
        println!("union_mesh_unsimplified saved!~~~");
        println!("simplify union_mesh...!");
        let remove_count = union_mesh.simplify();
        dbg!(remove_count);
        let _ = union_mesh.save_to_obj("./meshes", "union_mesh", 1.0 / 100.0);
        println!("union_mesh saved!~~~");
    }

    // test hole punching..
    {
        println!("===================== generate square_mesh... ===================== ");
        let mut square_bsp_tree = BspTree::<i128>::new(1000);
        let box_a_planes: Vec<_> = convex_shape::ConvexShape::bounding_box(100, 0)
            .plane_values()
            .copied()
            .collect();
        for split_plane in box_a_planes {
            square_bsp_tree.cut(split_plane);
        }

        let mut brush_bsptree = BspTree::<i128>::new(1000);

        let dir_z = Vec3::new([0.0, 0.0, 1.0]);
        brush_bsptree.cut(Plane::from_n_and_r0_vec3(dir_z * 1000.0, dir_z * 350.0));
        brush_bsptree.cut(Plane::from_n_and_r0_vec3(dir_z * -1000.0, dir_z * -350.0));

        let n_planes = 20;
        let r = 20.0;
        for index in 0..n_planes {
            let phi = std::f64::consts::TAU * (index as f64 / n_planes as f64);
            let x = phi.cos();
            let y = phi.sin();
            let dir = Vec3::new([x, y, 0.0]);
            let p = dir * r;
            let split_plane = Plane::from_n_and_r0_vec3(dir * 1000.0, p);
            brush_bsptree.cut(split_plane);
        }

        brush_bsptree.translate(0, 0, -25);

        square_bsp_tree.subtract(brush_bsptree.clone());

        let mut square_mesh = PolyMesh::from_bsp_tree(&square_bsp_tree);
        square_mesh.simplify();
        let _ = square_mesh.save_to_obj("./meshes", "square_mesh", 1.0 / 100.0);
        println!("square_mesh saved!~~~");
    }
}
