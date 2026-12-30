#![feature(gca_min_const_items, gca_const_items, gca_macroless_args, generic_const_items)]
/// Based on:
/// Fast Exact Booleans for Iterated CSG using Octree-Embedded BSPs
/// https://arxiv.org/abs/2103.02486
/// https://www.graphics.rwth-aachen.de/media/papers/339/ember_exact_mesh_booleans_via_efficient_and_robust_local_arrangements.pdf
/// http://www.gilbertbernstein.org/resources/booleans2009.pdf
/// https://sci-hub.st/10.1109/tvcg.2012.104
pub mod bsp;
pub mod halfedge;
pub mod polymesh;
pub mod primitives;
pub mod sorted_tuple;
pub mod trait_aliases;
pub mod tree_traversal;
pub mod util;

pub use crate::bsp::{BspTree, BspTree2D, BspTree3D};
pub use crate::polymesh::PolyMesh;

// re-exports
pub mod external {
    pub use clifmath;
    pub use num_bigint;
    pub use num_bigint::BigInt;
    pub use num_integer;
    pub use num_rational;
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::bsp::BspTree3D;
    use crate::polymesh::PolyMesh;
    use crate::trait_aliases::OrderedField;
    use num_traits::ToPrimitive;

    fn simplify_and_save_test_bsp<F>(bsp: BspTree3D<F>, name: &str)
    where
        F: OrderedField + ToPrimitive + num_integer::Integer + num_bigint::ToBigInt,
    {
        let unit_length: f64 = 100.0; // 1m
        let mut mesh = PolyMesh::from_bsp_tree(&bsp);
        let res = mesh.simplify();
        let _ = mesh.save_to_obj_y_up("./meshes", name, 1.0 / unit_length);
        assert!(!res.is_err());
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
        save_test_bsp(bsp, "empty")
    }

    #[test]
    fn test_simplify_empty() {
        let bsp = bsp::BspTree3D::new(100);
        simplify_and_save_test_bsp(bsp, "empty")
    }
}
