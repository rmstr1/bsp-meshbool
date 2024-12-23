use super::bsp_node::{BspNode, Internal};
use super::bsp_tree::{BoundaryPolytope, BspTree};
use super::convex_shape_3d::ConvexShape3D;
use crate::polymesh::PolyMesh;
use crate::primitives::{Plane3D, Point3D};
use crate::trait_aliases::OrderedField;
use gmath::{vec3, ProjVec4};
use num_bigint::ToBigInt;
use num_integer::Integer;
use num_traits::ToPrimitive;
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

    pub fn empty(r_bounding_box: F) -> Self {
        Self {
            bounding_shape: ConvexShape3D::bounding_box(r_bounding_box),
            nodes: vec![BspNode::Leaf(false)],
        }
    }

    pub fn from_facelist(bb_size: F, verts: impl Iterator<Item = ProjVec4<F>>, faces: &[Vec<usize>]) -> Self
    where
        F: Integer,
    {
        let mut bsp = Self::new(bb_size);

        bsp.add_facelist(verts, faces);

        bsp
    }

    pub fn reconstruct(self, bb_size: F) -> Self
    where
        F: Integer + ToPrimitive + ToBigInt,
    {
        let polymesh = PolyMesh::preview_from_bsp_tree(&self);
        let (verts, faces) = polymesh.as_facelist();
        Self::from_facelist(bb_size, verts.into_iter().map(|vert| vert.inner), &faces)
    }

    pub fn add_facelist(&mut self, verts: impl Iterator<Item = ProjVec4<F>>, faces: &[Vec<usize>])
    where
        F: Integer,
    {
        let positive_w_verts: Vec<_> = verts.map(|v| v.clone() * v.w().signum()).collect();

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

            if plane.is_degenerate() {
                // discard degenerate face
                continue;
            }

            plane.simplify_integer_coefs();

            let pts: Vec<_> = face_projvecs
                .into_iter()
                .map(|projvec| Point3D { inner: projvec })
                .collect();

            self.insert_polygon(&pts, plane);
        }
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
    pub(crate) fn boundary_polygons(&self, remove_t_shaped_connections: bool) -> Vec<BoundaryPolytope<F, 3>> {
        let leaf_shapes_cache: HashMap<_, _> = self.iter_leafs_with_shapes().collect();

        let sibm: Vec<_> = self
            .iter_shapes_with_sibling_mapping()
            .filter(|(node_id, _shape, _sibling_mapping)| self.nodes[*node_id].is_leaf_inside())
            .collect();

        sibm.into_par_iter()
            .flat_map_iter(|(_node_id, shape, sibling_mapping)| {
                let mut boundary_polygons = Vec::new();

                for (plane_id, face_polygon) in shape.iter_face_shapes() {
                    let plane = shape.hyperplane(plane_id).clone();
                    let outwards_facing_plane = shape.canonically_oriented_hyperplane(plane).unwrap();

                    if plane_id < self.bounding_shape().n_hyperplanes() {
                        // extra checks for planes that are part of the bounding shape since they are not inserted into the sibling_mapping.
                        // TODO: add boundary shape into sibling mapping???
                        boundary_polygons.push(BoundaryPolytope {
                            hyperplane: outwards_facing_plane,
                            points: BTreeSet::from_iter(face_polygon.points()),
                        });
                    } else {
                        let sibling_id = sibling_mapping[&plane_id];
                        let other_plane_ids: Vec<_> = face_polygon
                            .hyperplane_ids()
                            .filter(|id| **id != plane_id)
                            .copied()
                            .collect();

                        // leaf shapes of the sibling bsp of the current plane that contain the plane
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

                        // cut polygons against outer sibling leaf shapes (which contain the current plane) to extract boundary polygons
                        for (sibling_outer_leaf_id, sibling_outer_leaf_shape) in sibling_outer_leaf_shapes.iter() {
                            if let Some(cut_face) =
                                face_polygon.intersect_shapes_on_hyperplane(&sibling_outer_leaf_shape, plane_id)
                            {
                                if let Some(&(_, point_planes)) = cut_face.point_entries().first() {
                                    let mut points = BTreeSet::from_iter(cut_face.points());

                                    // Test both point planes that are not the polygon normal plane against all other points;
                                    // if one of the plane contains all other points, the face is degenerate (colinear).
                                    let colinear = point_planes
                                        .into_iter()
                                        .filter(|test_plane_id| *test_plane_id != plane_id)
                                        .any(|test_plane_id| {
                                            let test_plane = cut_face.hyperplane(test_plane_id);
                                            points.iter().all(|point| point.classify_by(test_plane) == F::zero())
                                        });

                                    // ignore degenerate faces
                                    if !colinear {
                                        // remove t-shaped connections for generating a manifold mesh (without holes).
                                        if remove_t_shaped_connections {
                                            // add intersection points with other inner and outer outer sibling leaf shapes on the current plane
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

                                            // add intersection points of shapes that do not contain the current plane, but may still intersect it at its border
                                            for (_id, other_plane_id, reprune_shape) in other_plane_ids
                                                .iter()
                                                .filter_map(|other_plane_id| {
                                                    if let Some(sibling_id) = sibling_mapping.get(other_plane_id) {
                                                        Some(self.iter_subtree_leafs(*sibling_id).filter_map(
                                                            |node_id| {
                                                                Some((
                                                                    node_id,
                                                                    *other_plane_id,
                                                                    leaf_shapes_cache.get(&node_id)?,
                                                                ))
                                                            },
                                                        ))
                                                    } else {
                                                        // sibling_mapping might not contain other_plane_id if the plane is adjacent to the bouunding box.
                                                        None
                                                    }
                                                })
                                                .flatten()
                                            {
                                                if let Some(cut_cut_points) = cut_face.get_points_on_line_segment(
                                                    &reprune_shape,
                                                    plane_id,
                                                    other_plane_id,
                                                ) {
                                                    points.extend(cut_cut_points);
                                                }
                                            }
                                        }

                                        boundary_polygons.push(BoundaryPolytope {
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

    //=====
    pub fn verts(&self) -> Vec<(Point3D<F>, Vec<Plane3D<F>>)>
    where
        F: ToPrimitive,
    {
        let mut polymesh = PolyMesh::from_bsp_tree(self);
        let _remove_count = polymesh.simplify();
        polymesh
            .halfedge_mesh
            .verts
            .iter()
            .map(|(vert_id, vert)| {
                let mut faces: Vec<_> = polymesh
                    .halfedge_mesh
                    .iter_vert_adjacent_faces(vert_id)
                    .map(|(_, face)| face.data)
                    .collect();
                faces.dedup();
                if faces.len() >= 2 && faces[0] == faces[faces.len() - 1] {
                    // circular dedup...
                    faces.pop();
                }
                (vert.data.clone(), faces)
            })
            .collect()
    }

    pub fn edges(&self) -> Vec<([Point3D<F>; 2], [Plane3D<F>; 2])>
    where
        F: ToPrimitive,
    {
        let mut polymesh = PolyMesh::from_bsp_tree(self);
        let _remove_count = polymesh.simplify();
        polymesh.interior_edges()
    }

    pub fn edges_filtered(
        &self,
        min_edge_length: f64,
        max_edge_interior_angle: f64,
    ) -> Vec<([Point3D<F>; 2], [Plane3D<F>; 2])>
    where
        F: Integer + ToPrimitive + ToBigInt,
    {
        self.edges()
            .into_iter()
            .filter_map(|([a, b], [face_a, face_b])| {
                if face_a == face_b {
                    return None;
                }

                let a_f64 = a.to_vec3_f64();
                let b_f64 = b.to_vec3_f64();

                if (a_f64 - b_f64).norm() <= min_edge_length {
                    return None;
                }

                let n_a = face_a.normal_vector_f64();
                let n_b = face_b.normal_vector_f64();

                let edge_direction = (b_f64 - a_f64).normalize();
                let face_normal_angle = n_a.cross(n_b).dot(edge_direction).atan2(n_a.dot(n_b)); // signed angle between plane normals; TODO: check if this is correct...
                let edge_interior_angle =
                    std::f64::consts::TAU - (face_normal_angle + std::f64::consts::PI) % std::f64::consts::TAU; // interior angle between edge faces

                if edge_interior_angle <= max_edge_interior_angle {
                    return Some(([a, b], [face_a, face_b]));
                } else {
                    return None;
                }
            })
            .collect()
    }

    //
    pub fn clamp_x(&mut self, min: i128, max: i128)
    where
        F: Integer + From<i128>,
    {
        self.cut(Plane3D::from_n_and_r0(
            vec3(F::from(-1), F::zero(), F::zero()),
            vec3(F::from(min), F::zero(), F::zero()),
        ));
        self.cut(Plane3D::from_n_and_r0(
            vec3(F::from(1), F::zero(), F::zero()),
            vec3(F::from(max), F::zero(), F::zero()),
        ));
    }

    pub fn clamp_y(&mut self, min: i128, max: i128)
    where
        F: Integer + From<i128>,
    {
        self.cut(Plane3D::from_n_and_r0(
            vec3(F::zero(), F::from(-1), F::zero()),
            vec3(F::zero(), F::from(min), F::zero()),
        ));
        self.cut(Plane3D::from_n_and_r0(
            vec3(F::zero(), F::from(1), F::zero()),
            vec3(F::zero(), F::from(max), F::zero()),
        ));
    }

    pub fn clamp_z(&mut self, min: i128, max: i128)
    where
        F: Integer + From<i128>,
    {
        self.cut(Plane3D::from_n_and_r0(
            vec3(F::zero(), F::zero(), F::from(-1)),
            vec3(F::zero(), F::zero(), F::from(min)),
        ));
        self.cut(Plane3D::from_n_and_r0(
            vec3(F::zero(), F::zero(), F::from(1)),
            vec3(F::zero(), F::zero(), F::from(max)),
        ));
    }

    // -- transforms
    pub fn mirror_x(&mut self) {
        self.mirror_dim(0);
    }

    pub fn mirror_y(&mut self) {
        self.mirror_dim(1);
    }

    pub fn mirror_z(&mut self) {
        self.mirror_dim(2);
    }
}
