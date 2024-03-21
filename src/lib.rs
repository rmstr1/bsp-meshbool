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

pub use crate::brushes::{
    arches, bricks, brushes_2d, brushes_3d, consts, curves_2d, extrude, notch, profiles, slabs, sweep,
};

#[cfg(test)]
mod tests {
    use super::*;
    use crate::arches::ArchVariant;
    use crate::bsp::BspTree3D;
    use crate::param::Param;
    use crate::polymesh::PolyMesh;
    use crate::trait_aliases::OrderedField;
    use brushes::profiles::*;
    use gmath::vec3;
    use num_bigint::BigInt;
    use num_traits::ToPrimitive;
    use rand::prelude::*;

    fn simplify_and_save_test_bsp<F>(bsp: BspTree3D<F>, name: &str)
    where
        F: OrderedField + ToPrimitive + num_integer::Integer + num_bigint::ToBigInt,
    {
        let unit_length: f64 = 100.0; // 1m
        let mut mesh = PolyMesh::from_bsp_tree(&bsp);
        let res = mesh.simplify();
        assert!(!res.is_err());
        let _ = mesh.save_to_obj_y_up("./meshes", name, 1.0 / unit_length);
        println!("{name} saved!~~~");
    }

    fn save_test_bsp<F>(bsp: BspTree3D<F>, name: &str)
    where
        F: OrderedField + ToPrimitive + num_integer::Integer + num_bigint::ToBigInt,
    {
        let unit_length: f64 = 100.0; // 1m
        let mesh = PolyMesh::from_bsp_tree(&bsp);
        let _ = mesh.save_to_obj_y_up("./meshes", name, 1.0 / unit_length);
        println!("{name} saved!~~~");
    }

    #[test]
    fn test_all() {
        let mut rng = thread_rng();

        // test empty bsp tree..
        {
            println!("===================== generate empty bsp (just bounding box) ===================== ");
            let bsp = bsp::BspTree3D::new(100);
            simplify_and_save_test_bsp(bsp, "empty")
        }

        // test 2d bsp tree..
        //{
        //    let mut bsp_2d = brushes::brushes_2d::circle(vec2(0.0, 0.0), vec2(0.0, 1.0), 100.0, 7, 10000);
        //    dbg!(bsp_2d.to_simply_connected_vec2_curve());
        //    bsp_2d.translate([10, 10]);
        //    dbg!(bsp_2d.to_simply_connected_vec2_curve());
        //}

        // test 2d bsp tree..
        {
            println!("===================== extruded 2d bsp ===================== ");
            //let bsp_2d = brushes::brushes_2d::circle(vec2(0.0, 0.0), vec2(0.0, 1.0), 100.0, 7, 10000);
            //let variant = ProfileVariant::Triangle.build::<BigInt>(50, 50);
            //let variant = ProfileVariant::Convex(Convex { r: 50, n_points: 12 });
            //let variant = ProfileVariant::Concave(Concave { r: 40, n_points: 12 });
            //let variant = ProfileVariant::Beveled(Beveled {
            //    bevel_x: 10,
            //    bevel_y: 20,
            //});
            let variant = ProfileVariant::Stepped(Stepped { n_steps: 3 });

            // TODO: concave polygons on bounding box plane are not triangulated correctly.
            let bsp_2d = variant.build::<BigInt>(50, 50, false, false);

            save_test_bsp(bsp_2d.extrude_x(BigInt::from(1000)), "extrude_x");
            save_test_bsp(bsp_2d.extrude_y(BigInt::from(1000)), "extrude_y");
            save_test_bsp(bsp_2d.extrude_z(BigInt::from(1000)), "extrude_z");
        }

        // test 2d bsp tree..
        {
            println!("===================== extruded inverse 2d bsp ===================== ");
            //let variant = ProfileVariant::Convex(Convex { r: 50, n_points: 12 });
            //let variant = ProfileVariant::Concave(Concave { r: 40, n_points: 12 });
            //let variant = ProfileVariant::Stepped(Stepped { n_steps: 3 });
            let variant = ProfileVariant::Triangle;

            // TODO: concave polygons on bounding box plane are not triangulated correctly.
            let bsp_2d = variant.build::<BigInt>(50, 50, false, false);

            let mut inverse_bsp_2d = brushes::brushes_2d::halfspace_x(10000);
            inverse_bsp_2d.subtract(bsp_2d.clone());

            save_test_bsp(inverse_bsp_2d.extrude_x(BigInt::from(100)), "extrude_inv_profile_x");
            save_test_bsp(inverse_bsp_2d.extrude_y(BigInt::from(100)), "extrude_inv_profile_y");
            save_test_bsp(inverse_bsp_2d.extrude_z(BigInt::from(100)), "extrude_inv_profile_z");
        }

        // test brick
        {
            println!("===================== generate test brick ===================== ");
            let bsp = brushes::bricks::brick_beveled_bottom::<BigInt>([120, 50, 40], [16, 16, 16]);
            simplify_and_save_test_bsp(bsp, "brick_mesh");
        }

        // test brick_notched
        {
            println!("===================== generate brick_notched ===================== ");
            let bsp = brushes::bricks::brick_notched::<BigInt>(
                [160, 160, 800],
                [9, 110],
                0.0,
                std::f64::consts::TAU / 3.0,
                25.0,
                40,
                &mut rng,
            );
            simplify_and_save_test_bsp(bsp, "brick_notched");
        }

        // test brick clipped
        {
            println!("===================== generate brick_clipped ===================== ");
            let bsp = brushes::bricks::brick_clipped::<BigInt>([160, 160, 800], 10);
            simplify_and_save_test_bsp(bsp, "brick_clipped");
        }

        // test brick clipped
        {
            println!("===================== generate test_z_axis_sign ===================== ");
            let mut bsp = brushes::brushes_3d::aa_octahedron_z_skewed::<BigInt>(100, 100, 100, 0);
            bsp.translate([100, 100, 100]);
            simplify_and_save_test_bsp(bsp, "test_z_axis_sign");
        }

        // test profiled slab
        {
            println!("===================== generate profiled_slab ===================== ");
            let variant = ProfileVariant::Stepped(Stepped { n_steps: 4 });
            //let variant = ProfileVariant::Triangle;
            //let variant = ProfileVariant::Beveled(Beveled {
            //    bevel_x: 10,
            //    bevel_y: 20,
            //});
            //let variant = ProfileVariant::Convex(Convex { r: 50, n_points: 6 });
            //let variant = ProfileVariant::Triangle;
            //let variant = ProfileVariant::Concave(Concave { r: 40, n_points: 6 });
            let profile_bsp2d = variant.build(50, 50, false, true);
            let bsp = brushes::slabs::profiled_slab::<BigInt>(160, 160, 50, &profile_bsp2d);
            simplify_and_save_test_bsp(bsp, "profiled_slab");
        }

        // test profile sweep..
        {
            println!("===================== generate profile_bsp ===================== ");

            //let profile_bsp2d = brushes::profiles::concave_bl::<BigInt>(150, 300, 50, 5, 10000);
            //let variant = ProfileVariant::Stepped(Stepped { n_steps: 3 });
            //let variant = ProfileVariant::Convex(Convex { segment_count: 6 });
            //let variant = ProfileVariant::Concave(Concave { segment_count: 6 });
            let variant = ProfileVariant::CymaReversa(CymaReversa { segment_count: 4 });
            //let variant = ProfileVariant::Beveled(Beveled {
            //    bevel_x: 100,
            //    bevel_y: 50,
            //});
            let profile_bsp2d = variant.build::<BigInt>(150, 250, true, true);
            //let profile_bsp2d = brushes::profiles::convex_bl::<BigInt>(50, 5, 10000);

            //let arch = ArchVariant::ThreeCentered(ThreeCentered {
            //    r_small: 300,
            //    arch_height: 400,
            //    segment_count: 6,
            //});

            //let arch = ArchVariant::Segmental(arches::Segmental {
            //    arch_height: 400,
            //    segment_count: 6,
            //});

            let arch = ArchVariant::Pointed(arches::Pointed {
                arch_height: 1100,
                segment_count: 6,
            });

            let sweep_bsp2d = arch.build::<BigInt>(1500, 2000);
            // ---

            let (sweep_bsp, verts, faces) = brushes::sweep::sweep_profile_bsp_loop(&profile_bsp2d, &sweep_bsp2d);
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

            simplify_and_save_test_bsp(sweep_bsp, "sweep_mesh");
        }

        // test column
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
            simplify_and_save_test_bsp(bsp, "column_type_1");
        }
    }
}
