#![feature(generic_const_exprs)]
#![allow(dead_code)]

mod brushes;
/// Based on:
/// Fast Exact Booleans for Iterated CSG using Octree-Embedded BSPs
/// https://arxiv.org/abs/2103.02486
/// https://www.graphics.rwth-aachen.de/media/papers/339/ember_exact_mesh_booleans_via_efficient_and_robust_local_arrangements.pdf
/// http://www.gilbertbernstein.org/resources/booleans2009.pdf
/// https://sci-hub.st/10.1109/tvcg.2012.104
mod bsp;
mod distributions;
mod interpolation;
mod polymesh;
mod primitives;
mod primitives_2d;
mod primitives_3d;
mod sorted_tuple;
mod trait_aliases;
mod tree_traversal;
mod util;

use crate::bsp::{BspTree2D, BspTree3D};
use crate::polymesh::PolyMesh;
use crate::primitives_2d::{Line2D, Point2D};
use crate::primitives_3d::{Plane3D, Point3D};
use gmath::vec2::vec2;
use gmath::vec3::{projvec3, vec3};
use num_bigint::BigInt;
use num_traits::{One, ToPrimitive};
use rand::prelude::*;

fn main() {
    let mut rng = thread_rng();

    let unit_length: f64 = 100.0;

    // test 2d bsp tree..
    {
        println!("===================== generate 2d bsp ===================== ");
        let mut bsp_circ = brushes::circle(vec2(0.0, 0.0), vec2(0.0, 1.0), 100.0, 7, 10000);
        bsp_circ.cut(Line2D::from_n_and_r0(vec2(1, 0), vec2(0, 0)));
        dbg!(bsp_circ.boundary_line_segments().len());
        dbg!(brushes::simply_connected_curve_from_bsp_tree_2d(&bsp_circ).len());

        let mut bsp = BspTree2D::<i128>::new(100);
        bsp.cut(Line2D::from_n_and_r0(vec2(1, 1), vec2(5, 5)));
        dbg!(bsp.boundary_line_segments().len());
        dbg!(brushes::simply_connected_curve_from_bsp_tree_2d(&bsp).len());
    }

    // test columnd
    {
        println!("===================== generate test column ===================== ");

        let bsp = brushes::column_notched::<BigInt>(80, 80, 800, 6, &mut rng);
        let mut notched_column_mesh = PolyMesh::from_bsp_tree(&bsp, |val| val.to_f64().unwrap());
        notched_column_mesh.simplify();
        let _ = notched_column_mesh.save_to_obj_y_up("./meshes", "notched_column_mesh", 1.0 / unit_length, |val| {
            val.to_f64().unwrap()
        });
        println!("notched_column_mesh saved!~~~");
    }

    // test brick
    {
        println!("===================== generate test brick ===================== ");

        let bsp = brushes::brick_beveled_bottom::<BigInt>(120, 50, 40, 5);
        let mut brick_mesh = PolyMesh::from_bsp_tree(&bsp, |val| val.to_f64().unwrap());
        brick_mesh.simplify();
        let _ = brick_mesh.save_to_obj_y_up("./meshes", "brick_mesh", 1.0 / unit_length, |val| val.to_f64().unwrap());
        println!("brick_mesh saved!~~~");

        // =====

        let (bsp, verts, faces) = brushes::sweep_brick::<BigInt>(120, 50, 40, 5);

        let test_verts: Vec<_> = verts
            .iter()
            .map(|v| {
                gmath::vec3::Vec3::<f64>::new([
                    v.x().to_f64().unwrap(),
                    v.y().to_f64().unwrap(),
                    v.z().to_f64().unwrap(),
                ]) / v.w().to_f64().unwrap()
            })
            .collect();

        let _ = crate::util::save_facelist_to_obj_y_up("meshes", "testfacessweepbrick", &test_verts, &faces);
        println!("testfacessweepbrick saved!");

        let mut sweep_brick_mesh = PolyMesh::from_bsp_tree(&bsp, |val| val.to_f64().unwrap());
        sweep_brick_mesh.simplify();
        let _ = sweep_brick_mesh.save_to_obj_y_up("./meshes", "sweep_brick_mesh", 1.0 / unit_length, |val| {
            val.to_f64().unwrap()
        });
        println!("sweep_brick_mesh saved!~~~");
    }

    // test profile sweep..
    {
        println!("===================== generate profile_bsp ===================== ");

        let mut profile_bsp2d = brushes::circle(vec2(0.0, 0.0), vec2(0.0, 1.0), 8.0, 6, 10000);
        profile_bsp2d.translate([-8, 0]);
        //let mut b = profile_bsp2d.clone();
        //b.translate([-8, 0]);
        //let mut c = b.clone();
        //c.translate([-8, 0]);
        //profile_bsp2d.union(b);
        //profile_bsp2d.union(c);

        let profile_loop: Vec<_> = brushes::simply_connected_curve_from_bsp_tree_2d(&profile_bsp2d)
            .into_iter()
            .map(|pt| gmath::kvec::KVec::<f64, 1, 2, 0, 1>::new(pt.inner.coefs.map(|coef| coef as f64)))
            .collect();

        // ---

        //let sweep_bsp2d = brushes::circle(vec2(0.0, 60.0), vec2(0.0, 1.0).normalize(), 60.0, 12, 10000);
        //let sweep_bsp2d = brushes::aa_box_centered(vec2(0, 0), 100, 160, 10000);
        //let sweep_bsp2d = brushes::round_arch(BigInt::from(60), BigInt::from(160), 48, BigInt::from(10000));
        //let sweep_bsp2d = brushes::pointed_arch(
        //    BigInt::from(60),
        //    BigInt::from(80),
        //    BigInt::from(160),
        //    24,
        //    BigInt::from(10000),
        //);

        //let sweep_bsp2d = brushes::segmental_arch(
        //    BigInt::from(60),
        //    BigInt::from(80),
        //    BigInt::from(160),
        //    24,
        //    BigInt::from(10000),
        //);

        //let sweep_bsp2d = brushes::rounded_corner_arch(
        //    BigInt::from(20),
        //    BigInt::from(100),
        //    BigInt::from(160),
        //    24,
        //    BigInt::from(10000),
        //);

        let sweep_bsp2d = brushes::three_centered_arch(
            BigInt::from(30),
            BigInt::from(40),
            BigInt::from(150),
            BigInt::from(200),
            48,
            BigInt::from(10000),
        );

        //let sweep_bsp2d = brushes::four_centered_arch(
        //    BigInt::from(30),
        //    BigInt::from(40),
        //    BigInt::from(150),
        //    BigInt::from(100),
        //    BigInt::from(200),
        //    48,
        //    BigInt::from(10000),
        //);

        let sweep_loop: Vec<_> = brushes::simply_connected_curve_from_bsp_tree_2d(&sweep_bsp2d)
            .into_iter()
            .map(|mut pt| {
                pt.simplify_integer_coefs();
                let v = gmath::kvec::KVec::<f64, 1, 2, 0, 1>::new(pt.inner.coefs.map(|coef| coef.to_f64().unwrap()))
                    .project_to_vec2();
                vec3(*v.x(), 0.0, *v.y())
            })
            .collect();
        // ---

        let (sweep_bsp, verts, faces) = brushes::loop_sweep_profile(BigInt::from(10000), &profile_loop, &sweep_loop);
        dbg!(sweep_bsp.size());
        println!("sweep_bsp generated!");

        // test rm
        let test_verts: Vec<_> = verts
            .iter()
            .map(|v| {
                gmath::vec3::Vec3::<f64>::new([
                    v.x().to_f64().unwrap(),
                    v.y().to_f64().unwrap(),
                    v.z().to_f64().unwrap(),
                ]) / v.w().to_f64().unwrap()
            })
            .collect();

        let _ = crate::util::save_facelist_to_obj_y_up("meshes", "test_faces_from_sweep", &test_verts, &faces);
        println!("test_faces_from_sweep saved!");
        //----

        let mut sweep_mesh = PolyMesh::from_bsp_tree(&sweep_bsp, |val| val.to_f64().unwrap());
        println!("sweep_mesh generated!");

        let _ = sweep_mesh.save_to_obj_y_up("./meshes", "sweep_mesh_unsimplified", 1.0 / unit_length, |val| {
            val.to_f64().unwrap()
        });
        println!("sweep_mesh_unsimplified saved!");

        sweep_mesh.simplify();
        println!("sweep_mesh simplified!");

        let _ = sweep_mesh.save_to_obj_y_up("./meshes", "sweep_mesh", 1.0 / unit_length, |val| val.to_f64().unwrap());
        println!("sweep_mesh saved!");
    }

    /*
    // test boxes..
    {
        println!("===================== generate test mesh ===================== ");
        let mut bsp = brushes::aa_box_centered::<i128>(50, 50, 50);
        let mut brush_1 = brushes::aa_box_centered(40, 40, 40);
        let mut brush_2 = brush_1.clone();

        brush_1.translate([0, -20, -10]);
        brush_2.translate([0, 30, 50]);
        //
        bsp.union(brush_2);
        bsp.subtract(brush_1);

        let mut a_mesh = PolyMesh::from_bsp_tree(&bsp, |val| val.to_f64().unwrap());
        let _ = a_mesh.save_to_obj_y_up("./meshes", "test_mesh_unsimplified", 1.0 / unit_length, |val| {
            val.to_f64().unwrap()
        });
        a_mesh.simplify();
        let _ = a_mesh.save_to_obj_y_up("./meshes", "test_mesh", 1.0 / unit_length, |val| val.to_f64().unwrap());
    }

    {
        println!("===================== generate portal_mesh... ===================== ");
        let mut bsp = brushes::aa_box_centered(100, 100, 100);
        let step_size = 6;

        let mut brush = brushes::round_arch_3d(40, 140, 700, 10);
        brush.translate([0, 0, -100]);
        bsp.subtract(brush);

        let n_steps = 4;

        for step in 0..n_steps {
            let mut step_brush = brushes::round_arch_3d(
                40 + step_size * (step + 1),
                140 + step_size * (step + 1),
                step_size * 2,
                10,
            );
            step_brush.translate([-100 + (n_steps - 1 - step) * step_size, 0, -100]);
            bsp.subtract(step_brush.clone());
        }

        dbg!("generating polymesh");
        let mut portal_mesh = PolyMesh::from_bsp_tree(&bsp, |val| val.to_f64().unwrap());
        let _ = portal_mesh.save_to_obj_y_up("./meshes", "portal_mesh_unsimplified", 1.0 / unit_length, |val| {
            val.to_f64().unwrap()
        });
        dbg!("simplifying");
        portal_mesh.simplify();
        let _ = portal_mesh.save_to_obj_y_up("./meshes", "portal_mesh", 1.0 / unit_length, |val| {
            val.to_f64().unwrap()
        });
        println!("portal_mesh saved!~~~");
    }

    // test vault..
    {
        println!("===================== generate vault_mesh... ===================== ");
        let mut bsp = brushes::aa_box_centered(100, 100, 100);

        let mut brush = brushes::round_arch_3d(20, 80, 700, 5);

        brush.translate([0, 0, 0]);

        bsp.subtract(brush.clone());

        brush.translate([0, -50, 0]);
        bsp.subtract(brush.clone());

        brush.translate([0, -50, 0]);
        bsp.subtract(brush.clone());

        brush.translate([0, 50 * 3, 0]);
        bsp.subtract(brush.clone());

        brush.translate([0, 50, 0]);
        bsp.subtract(brush.clone());

        // rotate
        brush.rotate_dim_a_onto_dim_b(0, 1);
        bsp.subtract(brush.clone());

        brush.translate([-50, 0, 0]);
        bsp.subtract(brush.clone());

        brush.translate([-50, 0, 0]);
        bsp.subtract(brush.clone());

        brush.translate([-50, 0, 0]);
        bsp.subtract(brush.clone());

        brush.translate([-50, 0, 0]);
        bsp.subtract(brush.clone());

        dbg!("generating polymesh");
        let mut vault_mesh = PolyMesh::from_bsp_tree(&bsp, |val| val.to_f64().unwrap());
        let _ = vault_mesh.save_to_obj_y_up("./meshes", "vault_mesh_unsimplified", 1.0 / unit_length, |val| {
            val.to_f64().unwrap()
        });
        dbg!("simplifying");
        vault_mesh.simplify();
        let _ = vault_mesh.save_to_obj_y_up("./meshes", "vault_mesh", 1.0 / unit_length, |val| val.to_f64().unwrap());
        println!("vault_mesh saved!~~~");
    }

    // test rebuild..
    {
        println!("===================== rebuild test mesh ===================== ");
        //let (verts3, mut faces) = util::obj_y_up_to_facelist_z_up("./meshes/test_mesh_unsimplified.obj");
        let (verts3, mut faces) = util::obj_y_up_to_facelist_z_up("./meshes/portal_mesh.obj");
        //let (verts3, mut faces) = util::obj_y_up_to_facelist_z_up("./meshes/vault_mesh.obj"); // TODO: crashes for vault_mesh
        let unit_length = unit_length;
        let projvecs: Vec<_> = verts3
            .into_iter()
            .map(|vert| {
                let [x, y, z] = (vert * unit_length).coefs;
                vec3::<BigInt>(
                    BigInt::from(x.round() as i128),
                    BigInt::from(y.round() as i128),
                    BigInt::from(z.round() as i128),
                )
                .with_w(BigInt::one())
            })
            .collect();

        // TODO: randomize order
        faces.shuffle(&mut rng);

        let bsp = BspTree3D::from_facelist(BigInt::from(1000_i128), &projvecs, &faces);

        let mut rebuilt_mesh = PolyMesh::from_bsp_tree(&bsp, |ratio| ratio.to_f64().unwrap());
        let _ = rebuilt_mesh.save_to_obj_y_up("./meshes", "rebuilt_mesh_unsimplified", 1.0 / unit_length, |ratio| {
            ratio.to_f64().unwrap()
        });
        rebuilt_mesh.simplify();
        let _ = rebuilt_mesh.save_to_obj_y_up("./meshes", "rebuilt_mesh", 1.0 / unit_length, |ratio| {
            ratio.to_f64().unwrap()
        });
    }*/
}
