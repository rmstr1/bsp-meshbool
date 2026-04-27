#![feature(generic_const_exprs)]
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
    arches, bricks, brushes_2d, brushes_3d, cliffs, consts, curves_2d, extrude, notch, profiles, slabs, sweep,
};

// re-exports
pub mod external {
    pub use gmath;
    pub use num_bigint;
    pub use num_bigint::BigInt;
    pub use num_integer;
    pub use num_rational;
    pub use rand;
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::arches::ArchVariant;
    use crate::brushes_3d::*;
    use crate::bsp::BspTree3D;
    use crate::consts::R_BB;
    use crate::param::Param;
    use crate::polymesh::PolyMesh;
    use crate::trait_aliases::OrderedField;
    use brushes::profiles::*;
    use gmath::vec3;
    use num_bigint::BigInt;
    use num_traits::ToPrimitive;

    fn simplify_and_save_test_bsp<F>(bsp: BspTree3D<F>, name: &str)
    where
        F: OrderedField + ToPrimitive + num_integer::Integer + num_bigint::ToBigInt,
    {
        let unit_length: f64 = 100.0; // 1m
        let mut mesh = PolyMesh::from_bsp_tree(&bsp);
        let _ = mesh.save_to_obj_y_up("./meshes", &(name.to_string() + "_unsimplified"), 1.0 / unit_length);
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

    // test empty bsp tree..
    #[test]
    fn test_empty() {
        let bsp = bsp::BspTree3D::new(100);
        simplify_and_save_test_bsp(bsp, "empty")
    }

    #[test]
    fn test_extrude() {
        //let bsp_2d = brushes::brushes_2d::circle(vec2(0.0, 0.0), vec2(0.0, 1.0), 100.0, 7, 10000);
        //let variant = ProfileVariant::Triangle.build::<BigInt>(50, 50);
        //let variant = ProfileVariant::Convex(Convex { r: 50, n_points: 12 });
        //let variant = ProfileVariant::Concave(Concave { r: 40, n_points: 12 });
        //let variant = ProfileVariant::Beveled(Beveled {
        //    bevel_x: 10,
        //    bevel_y: 20,
        //});
        //let variant = ProfileVariant::Stepped(Stepped { n_steps: 3 });
        let variant = ProfileVariant::CymaRecta(CymaRecta { segment_count: 4 });

        // TODO: concave polygons on bounding box plane are not triangulated correctly.
        let bsp_2d = variant.build::<BigInt>(160, 160, false, false);

        save_test_bsp(bsp_2d.extrude_x(BigInt::from(1000)), "extrude_x");
        save_test_bsp(bsp_2d.extrude_y(BigInt::from(1000)), "extrude_y");
        save_test_bsp(bsp_2d.extrude_z(BigInt::from(1000)), "extrude_z");
    }

    #[test]
    fn test_extrude_inverse() {
        //let variant = ProfileVariant::Convex(Convex { r: 50, n_points: 12 });
        //let variant = ProfileVariant::Concave(Concave { r: 40, n_points: 12 });
        //let variant = ProfileVariant::Stepped(Stepped { n_steps: 3 });
        //let variant = ProfileVariant::Triangle;
        let variant = ProfileVariant::CymaRecta(CymaRecta { segment_count: 4 });

        // TODO: concave polygons on bounding box plane are not triangulated correctly.
        let bsp_2d = variant.build::<BigInt>(160, 160, false, false);

        let mut inverse_bsp_2d = brushes::brushes_2d::halfspace_x(10000);
        inverse_bsp_2d.subtract(bsp_2d.clone());

        save_test_bsp(inverse_bsp_2d.extrude_x(BigInt::from(1000)), "extrude_inv_profile_x");
        save_test_bsp(inverse_bsp_2d.extrude_y(BigInt::from(1000)), "extrude_inv_profile_y");
        save_test_bsp(inverse_bsp_2d.extrude_z(BigInt::from(1000)), "extrude_inv_profile_z");
    }

    #[test]
    fn test_brick_mesh() {
        let bsp = brushes::bricks::brick_beveled_bottom::<BigInt>([120, 50, 40], [16, 16, 16]);
        simplify_and_save_test_bsp(bsp, "brick_mesh");
    }

    #[test]
    fn test_brick_notched() {
        let mut rng = rand::rng();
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

    #[test]
    fn test_clipped() {
        let bsp = brushes::bricks::brick_clipped::<BigInt>([160, 160, 800], 10);
        simplify_and_save_test_bsp(bsp, "brick_clipped");
    }

    #[test]
    fn test_z_axis_sign() {
        let mut bsp = brushes::brushes_3d::aa_octahedron_z_skewed::<BigInt>(100, 100, 100, 0);
        bsp.translate([100, 100, 100]);
        simplify_and_save_test_bsp(bsp, "test_z_axis_sign");
    }

    #[test]
    fn test_profiled_slab() {
        //let variant = ProfileVariant::Stepped(Stepped { n_steps: 4 });
        let variant = ProfileVariant::EllipticBead(EllipticBead { segment_count: 7 });
        //let variant = ProfileVariant::Triangle;
        //let variant = ProfileVariant::Beveled(Beveled {
        //    bevel_x: 10,
        //    bevel_y: 20,
        //});
        //let variant = ProfileVariant::Convex(Convex { r: 50, n_points: 6 });
        //let variant = ProfileVariant::Triangle;
        //let variant = ProfileVariant::Concave(Concave { r: 40, n_points: 6 });
        let profile_bsp2d = variant.build(160, 160, false, true);
        let bsp = brushes::slabs::profiled_slab::<BigInt>(500, 500, 160, &profile_bsp2d);
        simplify_and_save_test_bsp(bsp, "profiled_slab");
    }

    #[test]
    fn test_profile_sweep() {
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

        let sweep_bsp = brushes::sweep::sweep_profile_bsp_loop(&profile_bsp2d, &sweep_bsp2d);
        dbg!(sweep_bsp.size());
        let sweep_bsp = sweep_bsp.reconstruct(BigInt::from(R_BB));
        dbg!(sweep_bsp.size());

        simplify_and_save_test_bsp(sweep_bsp, "sweep_mesh");
    }

    #[test]
    fn test_column() {
        let mut rng = rand::rng();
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

    #[test]
    fn test_random_convex() {
        let mut rng = rand::rng();
        let bsp = random_convex::<BigInt>(100, 10, &mut rng);
        simplify_and_save_test_bsp(bsp, "random_convex");
    }

    #[test]
    fn test_random_convex_top() {
        let mut rng = rand::rng();
        let bsp = random_convex_top::<BigInt>(100, 6, &mut rng);
        simplify_and_save_test_bsp(bsp, "random_convex_top");
    }

    #[test]
    fn test_random_convex_quad_slab() {
        let mut rng = rand::rng();

        let mut bsp1 =
            random_convex_quad_slab::<BigInt>(vec3(240.0, 320.0, 480.0), 12, -0.5..0.9, 0.0, 34.0..103.0, &mut rng);
        bsp1.translate([-200, 0, 0]);

        let mut bsp2 =
            random_convex_quad_slab::<BigInt>(vec3(240.0, 320.0, 480.0), 64, -0.99..0.99, 60.0, 0.0..10.0, &mut rng);
        bsp2.translate([200, 0, 0]);

        bsp1.union(bsp2);

        simplify_and_save_test_bsp(bsp1, "random_convex_quad_slab");
    }

    #[test]
    fn test_cliff_2() {
        let mut rng = rand::rng();

        let mut bsp = BspTree3D::<BigInt>::empty(BigInt::from(10000));

        for x in 0..5 {
            for y in 0..5 {
                //let w = 16;
                //let h = 15;
                //let size = vec3(w as f64, h as f64, 16.0 + (x * 4 + y * 4) as f64);
                //let mut cliff = cliff_2::<BigInt>(size, 12, 2.0..6.0, &mut rng); // small

                let w = 16 * 3;
                let h = 15 * 2;
                let size = vec3(w as f64, h as f64, 16.0 + (x * 4 + y * 4) as f64);
                let mut cliff = cliff_2::<BigInt>(size, 12, 4.0..12.0, &mut rng); // med

                //let w = 16 * 5;
                //let h = 15 * 4;
                //let size = vec3(w as f64, h as f64, 32.0 + (x * 4 + y * 4) as f64);
                //let mut cliff = cliff_2::<BigInt>(size, 12, 6.0..24.0, &mut rng); // large

                //let w = 16 * 5;
                //let h = 15 * 4;
                //let size = vec3(w as f64, h as f64, 16.0 + (x * 8 + y * 8) as f64);
                //let mut cliff = cliff_2::<BigInt>(size, 12, 16.0..32.0, &mut rng); // v2

                cliff.translate([x * (w * 2), y * (h * 2), 0]);

                bsp.union(cliff);
            }
        }

        simplify_and_save_test_bsp(bsp, "cliff_2");
    }

    #[test]
    fn test_cylinder() {
        let bsp = cylinder::<BigInt>(vec3(0.0, 0.0, 1.0), vec3(1.0, 0.0, 0.0), 10, 50, 9);
        simplify_and_save_test_bsp(bsp, "cylinder");
    }

    #[test]
    fn test_scythe() {
        let scale = 1; // TODO Fix broken mesh with larger scale
        let length = 12.0 * scale as f64;
        let rx = 1.0 * scale as f64;
        let ry = 2.0 * scale as f64;
        let curvature_scale = 1.0 * scale as f64;

        let c1: Vec<_> = curves_2d::aa_diamond_curve::<f64>(gmath::vec2(0.0, 0.0), 1.0 * rx, 1.0 * ry)
            .map(|v| v.with_w(1.0))
            .collect();

        let c2: Vec<_> = curves_2d::aa_diamond_curve::<f64>(gmath::vec2(0.0, 0.0), 0.75 * rx, 0.9 * ry)
            .map(|v| v.with_w(1.0))
            .collect();

        let c3: Vec<_> = curves_2d::aa_diamond_curve::<f64>(gmath::vec2(0.0, 0.0), 0.5 * rx, 0.5 * ry)
            .map(|v| v.with_w(1.0))
            .collect();

        let c4: Vec<_> = curves_2d::aa_diamond_curve::<f64>(gmath::vec2(0.0, 0.0), 0.0 * rx, 0.0 * ry)
            .map(|v| v.with_w(1.0))
            .collect();
        let profiles = vec![
            (vec3(0.0, -0.0 * length, 0.0 * curvature_scale), c1.clone()),
            (vec3(0.0, -0.33 * length, 0.3 * curvature_scale), c2.clone()),
            (vec3(0.0, -0.66 * length, -0.5 * curvature_scale), c3.clone()),
            (vec3(0.0, -1.0 * length, -2.0 * curvature_scale), c4.clone()),
        ];

        let mut head = sweep::sweep_multi_profile_curve(
            BigInt::from(1000 * scale),
            &profiles,
            vec3(0.0, -1.0, 0.0),
            vec3(0.0, -1.0, 0.0),
            false,
        );

        head.scale(36);

        simplify_and_save_test_bsp(head, "scythe");
    }

    #[test]
    fn this_fails_at_simplify_fix_this() {
        // NOTES: maybe faces in saddle-faces dont have correct normal vector?
        let length = 15.0;
        let rx = 1.0;
        let ry = 2.0;

        let c1: Vec<_> = curves_2d::aa_diamond_curve::<f64>(gmath::vec2(0.0, 0.0), rx * 1.0, ry * 2.0)
            .map(|v| v.with_w(rx * 1.0))
            .collect();

        let c2: Vec<_> = curves_2d::aa_diamond_curve::<f64>(gmath::vec2(0.0, 0.0), rx * 0.875, ry * 1.8)
            .map(|v| v.with_w(1.0))
            .collect();

        let c3: Vec<_> = curves_2d::aa_diamond_curve::<f64>(gmath::vec2(0.0, 0.0), rx * 0.5, ry * 1.0)
            .map(|v| v.with_w(1.0))
            .collect();

        let c4: Vec<_> = curves_2d::aa_diamond_curve::<f64>(gmath::vec2(0.0, 0.0), rx * 0.0, ry * 0.0)
            .map(|v| v.with_w(1.0))
            .collect();
        let profiles = vec![
            (vec3(0.0, 0.0, 0.0 * length), c1.clone()),
            (vec3(0.0, 0.5, 0.25 * length), c2.clone()),
            (vec3(0.0, 0.0, 0.5 * length), c3.clone()), //<< problem is y value here
            (vec3(0.0, -2.0, 1.0 * length), c4.clone()), //<< and y value here
        ];

        let sweep_bsp = sweep::sweep_multi_profile_curve(
            num_bigint::BigInt::from(1000),
            &profiles,
            vec3(0.0, 0.0, 1.0),
            vec3(0.0, 0.0, 1.0),
            false,
        );

        simplify_and_save_test_bsp(sweep_bsp, "broken");
    }
}
