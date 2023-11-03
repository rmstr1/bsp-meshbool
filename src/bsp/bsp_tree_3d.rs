use super::bsp_node::{BspNode, Internal};
use super::bsp_tree::{BoundaryPolytope, BspTree};
use super::convex_shape_3d::ConvexShape3D;
use crate::primitives_3d::{Plane3D, Point3D};
use crate::trait_aliases::OrderedField;
use gmath::vec4::ProjVec4;
use num_integer::Integer;
use rayon::prelude::*;
use std::collections::{BTreeSet, HashMap};

pub type BspTree3D<F> = BspTree<F, 3>;

impl<F> BspTree3D<F>
where
    F: OrderedField,
{
    pub fn new(r_bounding_box: F) -> Self {
        Self {
            bounding_shape: ConvexShape3D::bounding_box(r_bounding_box),
            nodes: vec![BspNode::Leaf(true)],
        }
    }

    pub fn translate(&mut self, x: F, y: F, z: F) {
        for node in self.nodes.iter_mut() {
            match node {
                BspNode::Internal(node) => node.splitter.translate([x.clone(), y.clone(), z.clone()]),
                BspNode::Leaf(_) => (),
            }
        }
    }

    pub fn from_facelist(bb_size: F, verts: &[ProjVec4<F>], faces: &[Vec<usize>]) -> Self
    where
        F: Integer,
    {
        let mut bsp = Self::new(bb_size);

        // TODO: plane orientation is wrong if some verts have negative w... why?
        // For now we can just make it positive
        let positive_w_verts: Vec<_> = verts.iter().map(|v| v.clone() * v.w().signum()).collect();

        for face in faces.into_iter() {
            assert!(face.len() > 2);

            let face_projvecs: Vec<_> = face
                .into_iter()
                .map(|vert_id| positive_w_verts[*vert_id].clone())
                .collect();

            // TODO: impl tis for polygons: first three points might be colinear => check other points
            let mut plane = Plane3D {
                inner: face_projvecs[0]
                    .clone()
                    .wedge(face_projvecs[1].clone())
                    .wedge(face_projvecs[2].clone()),
            };

            if plane.x() == &F::zero() && plane.y() == &F::zero() && plane.z() == &F::zero() {
                // discard degenerate face
                continue;
            }

            plane.simplify_integer_coefs();

            let pts: Vec<_> = face_projvecs
                .into_iter()
                .map(|projvec| Point3D { inner: projvec })
                .collect();

            bsp.insert_polygon(&pts, plane);
        }

        bsp
    }

    /// used to construct bsp tree from polygonal faces.
    /// Fast Exact Booleans for Iterated CSG using Octree-Embedded BSPs
    /// Section 3.6
    pub fn insert_polygon(&mut self, points: &[Point3D<F>], plane: Plane3D<F>) {
        let mut traversal = vec![(0, Vec::from(points))];

        while let Some((node_id, points)) = traversal.pop() {
            if points.len() < 3 {
                // TODO: impl this for polygons: more than 3 points might still be colinear
                continue;
            }
            match &self.nodes[node_id] {
                BspNode::Internal(internal) => {
                    if internal.splitter == plane {
                        //println!("xxx same plane skipped! in node {}", node_id);
                        continue;
                    }

                    let mut front_points = Vec::new();
                    let mut back_points = Vec::new();

                    let mut last_point = points.last().unwrap().clone();
                    let mut last_classify = last_point.classify_by(&internal.splitter);

                    for point in points {
                        let classify = point.classify_by(&internal.splitter);

                        if last_classify != F::zero() && classify != F::zero() && last_classify != classify {
                            // edge is split by plane
                            // => calculate split point and add it to front and back plane, in the correct position.
                            let new_point = Point3D {
                                inner: last_point
                                    .inner
                                    .wedge(point.inner.clone())
                                    .antiwedge(internal.splitter.inner.clone()),
                            };

                            if classify > F::zero() {
                                back_points.push(new_point.clone());
                                front_points.push(new_point);
                                front_points.push(point.clone());
                            } else {
                                front_points.push(new_point.clone());
                                back_points.push(new_point);
                                back_points.push(point.clone());
                            }
                        } else {
                            if classify > F::zero() {
                                // front
                                front_points.push(point.clone());
                            } else if classify < F::zero() {
                                // both points in back
                                back_points.push(point.clone());
                            } else {
                                // contact point
                                front_points.push(point.clone());
                                back_points.push(point.clone());
                            }
                        }

                        last_point = point;
                        last_classify = classify;
                    }

                    traversal.push((internal.front, front_points));
                    traversal.push((internal.back, back_points));
                }
                BspNode::Leaf(_) => {
                    let front_id = self.nodes.len();
                    let back_id = front_id + 1;
                    //println!(
                    //    " ----> inserted into {}; new front: {}, new back: {}",
                    //    node_id, front_id, back_id
                    //);
                    self.nodes.push(BspNode::Leaf(false)); // front leaf is outside by convention
                    self.nodes.push(BspNode::Leaf(true)); // back leaf is inside by convention
                    self.nodes[node_id] = BspNode::Internal(Internal {
                        splitter: plane.clone(),
                        front: front_id,
                        back: back_id,
                    })
                }
            }
        }
    }

    // ===== boundary extraction =====

    /// extract the boundary; cut polygons in a way that they form a manifoly mesh (no T-shaped connections that would introduce holes in halfedge mesh);
    pub fn boundary_polygons(&self) -> Vec<BoundaryPolytope<F, 3>>
    where
        F: std::marker::Sync + std::marker::Send,
    {
        let leaf_shapes_cache: HashMap<_, _> = self.iter_leafs_with_shapes().collect();

        let sibm: Vec<_> = self
            .iter_shapes_with_sibling_mapping()
            .filter(|(node_id, _shape, _sibling_mapping)| self.nodes[*node_id].is_leaf_inside())
            .collect();

        sibm.into_par_iter()
            .flat_map_iter(|(node_id, shape, sibling_mapping)| {
                let mut boundary_polygons = Vec::new();

                for (plane_id, face_polygon) in shape.iter_face_shapes() {
                    let plane = shape.hyperplane(plane_id).clone();
                    let outwards_facing_plane = match shape.plane_is_canonically_oriented(&plane) {
                        Some(canonical) => {
                            if canonical {
                                plane.clone()
                            } else {
                                plane.clone().inverted()
                            }
                        }
                        None => {
                            println!("zero-volume shape");
                            plane.clone()
                        }
                    };

                    if plane_id < self.bounding_shape().n_hyperplanes() {
                        // extra checks for planes that are part of the bounding shape since they are not inserted into the sibling_mapping.
                        boundary_polygons.push(BoundaryPolytope {
                            node_id,
                            sibling_node_id: None,
                            hyperplane: outwards_facing_plane,
                            points: BTreeSet::from_iter(face_polygon.points()),
                        });
                    } else {
                        let other_plane_ids: Vec<_> = face_polygon
                            .hyperplane_ids()
                            .filter(|id| **id != plane_id)
                            .copied()
                            .collect();

                        let sibling_id = sibling_mapping[&plane_id];

                        let (sibling_inner_leaf_shapes, sibling_outer_leaf_shapes): (Vec<_>, Vec<_>) = self
                            .iter_subtree_leafs(sibling_id)
                            .filter_map(|index| {
                                let shape = leaf_shapes_cache.get(&index)?;
                                if shape.contains_hyperplane_id(plane_id) {
                                    Some((index, shape))
                                } else {
                                    None
                                }
                            })
                            .partition(|(index, _shape)| self.nodes[*index].is_leaf_inside());

                        // cut polygons against outer sibling shapes.
                        for (sibling_outer_leaf_id, sibling_outer_leaf_shape) in sibling_outer_leaf_shapes.iter() {
                            if let Some(cut_face) =
                                face_polygon.intersect_shapes_on_hyperplane(&sibling_outer_leaf_shape, plane_id)
                            {
                                if let Some(&(_, point_planes)) = cut_face.point_entries().first() {
                                    let mut points = BTreeSet::from_iter(cut_face.points());

                                    // Test both point planes that are not the polygon normal plane against all other points;
                                    // if one of the plane contains all other points, the face is degenerate.
                                    let colinear = point_planes
                                        .into_iter()
                                        .filter(|test_plane_id| *test_plane_id != plane_id)
                                        .any(|test_plane_id| {
                                            let test_plane = cut_face.hyperplane(test_plane_id);
                                            points.iter().all(|point| point.classify_by(test_plane) == F::zero())
                                        });

                                    // ignore degenerate (colinear) faces
                                    // cut against other leaf shape and append resulting points to remove t-shaped connections and generate a manifold mesh.
                                    if !colinear {
                                        for (_id, reprune_shape) in sibling_outer_leaf_shapes
                                            .iter()
                                            .filter(|(id, _)| id != sibling_outer_leaf_id)
                                            .chain(sibling_inner_leaf_shapes.iter())
                                        {
                                            if let Some(cut_cut_points) =
                                                cut_face.get_points_on_same_plane_border(&reprune_shape, plane_id)
                                            {
                                                points.extend(cut_cut_points);
                                            }
                                        }

                                        for (_id, other_plane_id, reprune_shape) in
                                            other_plane_ids.iter().flat_map(|other_plane_id| {
                                                let sibling_id = sibling_mapping[other_plane_id];
                                                self.iter_subtree_leafs(sibling_id).filter_map(|node_id| {
                                                    Some((node_id, *other_plane_id, leaf_shapes_cache.get(&node_id)?))
                                                })
                                            })
                                        {
                                            if let Some(cut_cut_points) = cut_face.get_points_on_line_segment(
                                                &reprune_shape,
                                                plane_id,
                                                other_plane_id,
                                            ) {
                                                points.extend(cut_cut_points);
                                            }
                                        }

                                        boundary_polygons.push(BoundaryPolytope {
                                            node_id,
                                            sibling_node_id: Some(*sibling_outer_leaf_id),
                                            hyperplane: outwards_facing_plane.clone(),
                                            points,
                                        });
                                    }
                                }
                            }
                        }
                    }
                }
                boundary_polygons
            })
            .collect()
    }

    /// extract the boundary polygons without cutting polygons against other sibling nodes, so that the resulting polygon mesh may have t-connections
    /// used for bsp simplifiyation by reconstruction.
    pub fn boundary_polygons_non_manifold(&self) -> Vec<BoundaryPolytope<F, 3>>
    where
        F: std::marker::Sync + std::marker::Send,
    {
        let leaf_shapes_cache: HashMap<_, _> = self.iter_leafs_with_shapes().collect();

        let sibm: Vec<_> = self
            .iter_shapes_with_sibling_mapping()
            .filter(|(node_id, _shape, _sibling_mapping)| self.nodes[*node_id].is_leaf_inside())
            .collect();

        // collect all  polygons
        sibm.into_par_iter()
            .flat_map_iter(|(node_id, shape, sibling_mapping)| {
                let mut boundary_polygons = Vec::new();

                for (plane_id, face_polygon) in shape.iter_face_shapes() {
                    let plane = shape.hyperplane(plane_id).clone();
                    let outwards_facing_plane = match shape.plane_is_canonically_oriented(&plane) {
                        Some(canonical) => {
                            if canonical {
                                plane.clone()
                            } else {
                                plane.clone().inverted()
                            }
                        }
                        None => {
                            println!("zero-volume shape");
                            plane.clone()
                        }
                    };

                    if plane_id < self.bounding_shape().n_hyperplanes() {
                        // extra checks for planes that are part of the bounding shape since they are not inserted into the sibling_mapping.
                        boundary_polygons.push(BoundaryPolytope {
                            node_id,
                            sibling_node_id: None,
                            hyperplane: outwards_facing_plane,
                            points: BTreeSet::from_iter(face_polygon.points()),
                        });
                    } else {
                        let sibling_id = sibling_mapping[&plane_id];

                        let sibling_outer_leaf_shapes: Vec<_> = self
                            .iter_subtree_outer_leafs(sibling_id)
                            .filter_map(|index| {
                                let shape = leaf_shapes_cache.get(&index)?;
                                if shape.contains_hyperplane_id(plane_id) {
                                    Some((index, shape))
                                } else {
                                    None
                                }
                            })
                            .collect();

                        // cut polygons against outer sibling shapes.
                        for (sibling_outer_leaf_id, sibling_outer_leaf_shape) in sibling_outer_leaf_shapes.iter() {
                            if let Some(cut_face) =
                                face_polygon.intersect_shapes_on_hyperplane(sibling_outer_leaf_shape, plane_id)
                            {
                                if let Some(&(_, point_planes)) = cut_face.point_entries().first() {
                                    let points = BTreeSet::from_iter(cut_face.points());

                                    // Test both point planes that are not the polygon normal plane against all other points;
                                    // if one of the plane contains all other points, the face is degenerate.
                                    let colinear = point_planes
                                        .into_iter()
                                        .filter(|test_plane_id| *test_plane_id != plane_id)
                                        .any(|test_plane_id| {
                                            let test_plane = cut_face.hyperplane(test_plane_id);
                                            points.iter().all(|point| point.classify_by(test_plane) == F::zero())
                                        });

                                    // ignore degenerate (colinear) faces
                                    if !colinear {
                                        boundary_polygons.push(BoundaryPolytope {
                                            node_id,
                                            sibling_node_id: Some(*sibling_outer_leaf_id),
                                            hyperplane: outwards_facing_plane.clone(),
                                            points,
                                        });
                                    }
                                }
                            }
                        }
                    }
                }
                boundary_polygons
            })
            .collect()
    }
}
