#![feature(generic_const_exprs)]
#![allow(dead_code)]
/// Based on:
/// Fast Exact Booleans for Iterated CSG using Octree-Embedded BSPs
/// https://arxiv.org/abs/2103.02486
/// https://www.graphics.rwth-aachen.de/media/papers/339/ember_exact_mesh_booleans_via_efficient_and_robust_local_arrangements.pdf
/// http://www.gilbertbernstein.org/resources/booleans2009.pdf
/// https://sci-hub.st/10.1109/tvcg.2012.104
pub mod architecture;
pub mod brushes;
pub mod bsp;
pub mod interpolation;
pub mod param;
pub mod polymesh;
pub mod primitives;
pub mod sampling;
pub mod sh_grid;
pub mod sorted_tuple;
pub mod trait_aliases;
pub mod tree_traversal;
pub mod util;

pub use crate::bsp::{BspTree, BspTree2D, BspTree3D};
pub use crate::polymesh::PolyMesh;

pub use crate::brushes::{arches, brick, brushes_2d, brushes_3d, consts, notch, profiles, sweep};

#[cfg(test)]
mod tests {
    use super::*;
    use crate::bsp::{BspTree2D, BspTree3D};
    use crate::param::Param;
    use crate::polymesh::PolyMesh;
    use crate::primitives::{Line2D, Point2D};
    use crate::primitives::{Plane3D, Point3D};
    use gmath::vec2;
    use gmath::{projvec3, vec3};
    use num_bigint::BigInt;
    use num_traits::{One, ToPrimitive};
    use rand::prelude::*;
    #[test]
    fn test_all() {
        let mut rng = thread_rng();

        let unit_length: f64 = 100.0; // 1m

        // test empty bsp tree..
        {
            println!("===================== generate empty bsp (just bounding box) ===================== ");
            let bsp = bsp::BspTree3D::new(100);
            let empty = PolyMesh::from_bsp_tree(&bsp);
            let _ = empty.save_to_obj_y_up("./meshes", "empty", 1.0 / unit_length);
            println!("empty saved!~~~");
        }

        // test 2d bsp tree..
        {
            println!("===================== extruded 2d bsp ===================== ");
            let bsp_2d = brushes::brushes_2d::circle(vec2(0.0, 0.0), vec2(0.0, 1.0), 100.0, 7, 10000);
            //bsp_2d.cut(Line2D::from_n_and_r0(vec2(1, 0), vec2(0, 0)));

            let extrude_x = PolyMesh::from_bsp_tree(&bsp_2d.extrude_x(1000));
            let _ = extrude_x.save_to_obj_y_up("./meshes", "extrude_x", 1.0 / unit_length);
            println!("extrude_x saved!~~~");

            let extrude_y = PolyMesh::from_bsp_tree(&bsp_2d.extrude_y(1000));
            let _ = extrude_y.save_to_obj_y_up("./meshes", "extrude_y", 1.0 / unit_length);
            println!("extrude_y saved!~~~");

            let mut bsp_extrude_z = bsp_2d.extrude_z(1000);
            bsp_extrude_z.cut(Plane3D::from_n_and_r0(vec3(0, 1, 1), vec3(0, 0, 10)));
            let extrude_z = PolyMesh::from_bsp_tree(&bsp_extrude_z);
            let _ = extrude_z.save_to_obj_y_up("./meshes", "extrude_z_and_cut", 1.0 / unit_length);
            println!("extrude_z_and_cut saved!~~~");
        }

        // test columnd
        {
            println!("===================== generate test column ===================== ");
            let column_builder = architecture::column::ColumnBuilder {
                width: Param::Value(160),
                base_height: Param::Value(400),
                capital_height: Param::UniformRange([200, 300]),
                full_height: Param::Value(1800),
                notch_size: [9, 110],
            };

            let bsp = column_builder.build::<BigInt>(&mut rng);
            let mut column_type_1 = PolyMesh::from_bsp_tree(&bsp);
            let _ = column_type_1.save_to_obj_y_up("./meshes", "column_type_1_unsimplified", 1.0 / unit_length);
            column_type_1.simplify();
            let _ = column_type_1.save_to_obj_y_up("./meshes", "column_type_1", 1.0 / unit_length);
            println!("column_type_1 saved!~~~");
        }

        // test brick_notched
        {
            println!("===================== generate brick_notched ===================== ");
            let bsp = brushes::brushes_3d::brick_notched::<BigInt>(
                [160, 160, 800],
                [9, 110],
                0.0,
                std::f64::consts::TAU / 3.0,
                25.0,
                40,
                &mut rng,
            );
            let mut brick_notched = PolyMesh::from_bsp_tree(&bsp);
            //let _ = brick_notched.save_to_obj_y_up("./meshes", "brick_notched_unsimplified", 1.0 / unit_length);
            brick_notched.simplify();
            let _ = brick_notched.save_to_obj_y_up("./meshes", "brick_notched", 1.0 / unit_length);
            println!("brick_notched saved!~~~");
        }

        // test brick_notched
        {
            println!("===================== generate brick_clipped ===================== ");
            let bsp = brushes::brushes_3d::brick_clipped::<BigInt>([160, 160, 800], 10, &mut rng);
            let mut brick_clipped = PolyMesh::from_bsp_tree(&bsp);
            //let _ = brick_clipped.save_to_obj_y_up("./meshes", "brick_clipped_unsimplified", 1.0 / unit_length);
            brick_clipped.simplify();
            let _ = brick_clipped.save_to_obj_y_up("./meshes", "brick_clipped", 1.0 / unit_length);
            println!("brick_clipped saved!~~~");
        }

        // test notch
        {
            println!("===================== generate test notch ===================== ");
            let (bsp, verts, faces) = brushes::notch::notch::<BigInt>(
                100.0,
                200.0,
                0.0,
                vec3(0.0, 0.0, 0.0),
                vec3(0.0, 1.0, 0.0),
                vec3(0.0, 0.0, 1.0),
            );

            // test rm
            let test_verts: Vec<_> = verts
                .iter()
                .map(|v| {
                    gmath::Vec3::<f64>::new([
                        v.x().to_f64().unwrap(),
                        v.y().to_f64().unwrap(),
                        v.z().to_f64().unwrap(),
                    ]) / v.w().to_f64().unwrap()
                })
                .collect();

            let _ = crate::util::save_facelist_to_obj_y_up("meshes", "testnocthcsf", &test_verts, &faces);
            println!("testnocthcsf saved!");
            //----

            let notch = PolyMesh::from_bsp_tree(&bsp);
            let _ = notch.save_to_obj_y_up("./meshes", "notch", 1.0 / unit_length);
            println!("notch saved!~~~");
        }

        // test brick
        {
            println!("===================== generate test brick ===================== ");

            let bsp = brushes::brushes_3d::brick_beveled_bottom::<BigInt>([120, 50, 40], [16, 16, 16]);
            let mut brick_mesh = PolyMesh::from_bsp_tree(&bsp);
            brick_mesh.simplify();
            let _ = brick_mesh.save_to_obj_y_up("./meshes", "brick_mesh", 1.0 / unit_length);
            println!("brick_mesh saved!~~~");
        }

        // test profile sweep..
        {
            println!("===================== generate profile_bsp ===================== ");

            //let mut profile_bsp2d = brushes::brushes_2d::circle::<i128>(vec2(0.0, 0.0), vec2(0.0, 1.0), 8.0, 6, 10000);
            //profile_bsp2d.translate([-8, 0]);

            //let mut b = profile_bsp2d.clone();
            //b.translate([-8, 0]);
            //let mut c = b.clone();
            //c.translate([-8, 0]);
            //profile_bsp2d.union(b);
            //profile_bsp2d.union(c);

            //let profile_bsp2d = brushes::profiles::concave_bl::<i128>(150, 300, 50, 5, 10000);
            let profile_bsp2d = brushes::profiles::stepped_bl::<i128>(150, 150, 3, 10000);
            //let profile_bsp2d = brushes::profiles::convex_bl::<i128>(50, 5, 10000);
            let profile_loop: Vec<_> = profile_bsp2d.to_simply_connected_curve_f64();

            // ---

            //let sweep_bsp2d = brushes::arches::round_arch::<BigInt>(60, 160, 48, 10000);
            //let sweep_bsp2d = brushes::arches::pointed_arch::<BigInt>(
            //    600,
            //    800,
            //    1600,
            //    24,
            //    100000,
            //);

            //let sweep_bsp2d = brushes::arches::segmental_arch::<BigInt>(
            //    600,
            //    800,
            //    1600,
            //    24,
            //    100000,
            //);

            //let sweep_bsp2d = brushes::arches::rounded_corner_arch::<BigInt>(
            //    200,
            //    1000,
            //    1600,
            //    24,
            //    100000,
            //);

            let sweep_bsp2d = brushes::arches::three_centered_arch::<BigInt>(300, 400, 1500, 2000, 48, 100000);

            //let sweep_bsp2d = brushes::arches::four_centered_arch::<BigInt>(
            //    300,
            //    400,
            //    1500,
            //    1000,
            //    2000,
            //    48,
            //    100000,
            //);

            let sweep_loop: Vec<_> = sweep_bsp2d
                .to_simply_connected_vec2_curve()
                .into_iter()
                .map(|v| vec3(*v.x(), 0.0, *v.y()))
                .collect();
            // ---

            let (sweep_bsp, verts, faces) =
                brushes::sweep::loop_sweep_profile(BigInt::from(10000), &profile_loop, &sweep_loop);
            dbg!(sweep_bsp.size());
            println!("sweep_bsp generated!");

            // test rm
            let test_verts: Vec<_> = verts
                .iter()
                .map(|v| {
                    gmath::Vec3::<f64>::new([
                        v.x().to_f64().unwrap(),
                        v.y().to_f64().unwrap(),
                        v.z().to_f64().unwrap(),
                    ]) / v.w().to_f64().unwrap()
                })
                .collect();

            let _ = crate::util::save_facelist_to_obj_y_up("meshes", "test_faces_from_sweep", &test_verts, &faces);
            println!("test_faces_from_sweep saved!");
            //----

            let mut sweep_mesh = PolyMesh::from_bsp_tree(&sweep_bsp);
            println!("sweep_mesh generated!");

            let _ = sweep_mesh.save_to_obj_y_up("./meshes", "sweep_mesh_unsimplified", 1.0 / unit_length);
            println!("sweep_mesh_unsimplified saved!");

            sweep_mesh.simplify();
            println!("sweep_mesh simplified!");

            let _ = sweep_mesh.save_to_obj_y_up("./meshes", "sweep_mesh", 1.0 / unit_length);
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

            let mut a_mesh = PolyMesh::from_bsp_tree(&bsp);
            let _ = a_mesh.save_to_obj_y_up("./meshes", "test_mesh_unsimplified", 1.0 / unit_length);
            a_mesh.simplify();
            let _ = a_mesh.save_to_obj_y_up("./meshes", "test_mesh", 1.0 / unit_length);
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
            let mut vault_mesh = PolyMesh::from_bsp_tree(&bsp);
            let _ = vault_mesh.save_to_obj_y_up("./meshes", "vault_mesh_unsimplified", 1.0 / unit_length);
            dbg!("simplifying");
            vault_mesh.simplify();
            let _ = vault_mesh.save_to_obj_y_up("./meshes", "vault_mesh", 1.0 / unit_length);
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
}
