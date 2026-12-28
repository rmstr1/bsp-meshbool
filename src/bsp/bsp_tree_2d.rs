use super::bsp_node::{BspNode, Internal};
use super::bsp_tree::{BoundaryPolytope, BspTree};
use super::bsp_tree_3d::BspTree3D;
use super::convex_shape_2d::ConvexShape2D;
use crate::primitives::{Line2D, Point2D};
use crate::trait_aliases::OrderedField;
use clifmath::{ProjVec3, Vec2};
use num_bigint::ToBigInt;
use num_integer::Integer;
use num_traits::ToPrimitive;
use std::collections::BTreeMap;
use std::collections::{BTreeSet, HashMap};

pub type BspTree2D<F> = BspTree<F, 2>;

impl<F> BspTree2D<F>
where
    F: OrderedField,
{
    pub fn new(r_bounding_box: F) -> Self {
        BspTree {
            bounding_shape: ConvexShape2D::bounding_box(r_bounding_box),
            nodes: vec![BspNode::Leaf(true)],
        }
    }

    pub fn empty(r_bounding_box: F) -> Self {
        Self {
            bounding_shape: ConvexShape2D::bounding_box(r_bounding_box),
            nodes: vec![BspNode::Leaf(false)],
        }
    }

    pub fn from_f64_verts(verts: impl Iterator<Item = Vec2<f64>>, bb_size: F) -> Self
    where
        F: Integer + From<i128>,
    {
        let verts_mapped = verts.map(|v| {
            ProjVec3::new([
                F::from((*v.x()).round() as i128),
                F::from((*v.y()).round() as i128),
                F::one(),
            ])
        });
        Self::from_projvec_verts(verts_mapped, bb_size)
    }

    pub fn from_i128_verts(verts: impl Iterator<Item = Vec2<i128>>, bb_size: F) -> Self
    where
        F: Integer + From<i128>,
    {
        let verts_mapped = verts.map(|v| ProjVec3::new([F::from(*v.x()), F::from(*v.y()), F::one()]));
        Self::from_projvec_verts(verts_mapped, bb_size)
    }

    pub fn from_verts(verts: impl Iterator<Item = Vec2<F>>, bb_size: F) -> Self
    where
        F: Integer,
    {
        let verts_mapped = verts.map(|v| v.with_w(F::one()));
        Self::from_projvec_verts(verts_mapped, bb_size)
    }

    pub fn from_points(points: impl Iterator<Item = Point2D<F>>, bb_size: F) -> Self
    where
        F: Integer,
    {
        let verts = points.map(|v| v.inner);
        Self::from_projvec_verts(verts, bb_size)
    }

    pub fn reconstruct(self, bb_size: F) -> Self
    where
        F: Integer,
    {
        let mut curves = self.to_boundary_curves();
        match curves.pop() {
            Some(first) => {
                let mut base = BspTree2D::from_points(first.into_iter(), bb_size.clone());
                for curve in curves.into_iter() {
                    base.union(BspTree2D::from_points(curve.into_iter(), bb_size.clone()));
                }
                base
            }
            _ => BspTree2D::empty(bb_size),
        }
    }

    /// create bsp tree from counterclockwise vertex loop
    pub fn from_projvec_verts(verts: impl Iterator<Item = ProjVec3<F>>, bb_size: F) -> Self
    where
        F: Integer,
    {
        let mut positive_w_vert_loop: Vec<_> = verts.map(|v| v.clone() * v.w().signum()).collect();
        positive_w_vert_loop.push(positive_w_vert_loop[0].clone());

        if positive_w_vert_loop.len() < 3 {
            return Self::empty(bb_size);
        }

        let mut bsp = Self::new(bb_size);

        for window in positive_w_vert_loop.windows(2) {
            let a = window[0].clone();
            let b = window[1].clone();

            let mut line = Line2D {
                // if the points are given counterclockwise; the normal of a ^ b is pointing to the inside; therefore use b ^ a.
                inner: b.clone().wedge(a.clone()),
            };

            if line.is_degenerate() {
                // discard degenerate face
                continue;
            }

            line.simplify_integer_coefs();

            let pts = vec![Point2D { inner: a }, Point2D { inner: b }];

            bsp.insert_line_segment(&pts, line);
        }

        bsp
    }

    /// used to construct bsp tree from polygonal faces.
    /// Fast Exact Booleans for Iterated CSG using Octree-Embedded BSPs
    /// Section 3.6
    pub fn insert_line_segment(&mut self, points: &[Point2D<F>], line_segment: Line2D<F>) {
        let mut traversal = vec![(0, Vec::from(points))];

        while let Some((node_id, points)) = traversal.pop() {
            match &self.nodes[node_id] {
                BspNode::Internal(internal) => {
                    let mut front_points = Vec::new();
                    let mut back_points = Vec::new();
                    let mut n_contact_points = 0;

                    let mut last_point = points.iter().last().unwrap().clone();
                    let mut last_classify = last_point.classify_by(&internal.splitter);
                    // TODO: simplify this... there are only two points in a line segment...

                    for point in points {
                        let classify = point.classify_by(&internal.splitter);

                        if last_classify != F::zero() && classify != F::zero() && last_classify != classify {
                            // edge is split by line_segment
                            // => calculate split point and add it to front and back line_segment, in the correct position.

                            let new_point = Point2D {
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
                            // edge is on one side of line_segment, or one one of the edge points is a contact point.

                            if classify > F::zero() {
                                front_points.push(point.clone());
                            } else if classify < F::zero() {
                                back_points.push(point.clone());
                            } else {
                                front_points.push(point.clone());
                                back_points.push(point.clone());
                                n_contact_points += 1;
                            }
                        }

                        last_point = point;
                        last_classify = classify;
                    }

                    // front_points.len() != n_contact_points to ignore same-line_segment cut
                    if !front_points.is_empty() && front_points.len() != n_contact_points {
                        traversal.push((internal.front, front_points));
                    }

                    if !back_points.is_empty() && back_points.len() != n_contact_points {
                        traversal.push((internal.back, back_points));
                    }
                }
                BspNode::Leaf(_) => {
                    let front_id = self.nodes.len();
                    let back_id = front_id + 1;
                    self.nodes.push(BspNode::Leaf(false)); // front leaf is outside by convention
                    self.nodes.push(BspNode::Leaf(true)); // back leaf is inside by convention
                    self.nodes[node_id] = BspNode::Internal(Internal {
                        splitter: line_segment.clone(),
                        front: front_id,
                        back: back_id,
                    })
                }
            }
        }
    }

    // ===== boundary extraction =====

    /// extract the boundary polygons without cutting polygons against other sibling nodes, so that the resulting polygon mesh may have t-connections
    /// used for bsp simplifiyation by reconstruction.
    pub(crate) fn boundary_line_segments(&self) -> Vec<BoundaryPolytope<F, 2>> {
        let leaf_shapes_cache: HashMap<_, _> = self.iter_leafs_with_shapes().collect();
        let mut boundary = Vec::<BoundaryPolytope<F, 2>>::new();

        // collect all  polygons
        for (_node_id, shape, sibling_mapping) in self
            .iter_shapes_with_sibling_mapping()
            .filter(|(node_id, _shape, _sibling_mapping)| self.nodes[*node_id].is_leaf_inside())
        {
            for (line_id, face_shape) in shape.iter_face_shapes() {
                let line = shape.hyperplane(line_id).clone();
                let canonically_oriented_line = shape.canonically_oriented_hyperplane(line).unwrap();

                if line_id < self.bounding_shape().n_hyperplanes() {
                    // extra checks for planes that are part of the bounding shape since they are not inserted into the sibling_mapping.
                    boundary.push(BoundaryPolytope {
                        hyperplane: canonically_oriented_line,
                        points: BTreeSet::from_iter(face_shape.points()),
                    });
                } else {
                    let sibling_id = sibling_mapping[&line_id];

                    let sibling_outer_leaf_shapes: Vec<_> = self
                        .iter_subtree_outer_leafs(sibling_id)
                        .filter_map(|index| {
                            let shape = leaf_shapes_cache.get(&index)?;
                            if shape.contains_hyperplane_id(line_id) {
                                Some((index, shape))
                            } else {
                                None
                            }
                        })
                        .collect();

                    // cut boundary line segments against outer sibling shapes.
                    for (_sibling_outer_leaf_id, sibling_outer_leaf_shape) in sibling_outer_leaf_shapes.iter() {
                        if let Some(cut_face_shape) =
                            face_shape.intersect_shapes_on_hyperplane(sibling_outer_leaf_shape, line_id)
                        {
                            if let Some(&(_, point_planes)) = cut_face_shape.point_entries().first() {
                                let points = BTreeSet::from_iter(cut_face_shape.points());

                                // Test both point planes that are not the polygon normal line against all other points;
                                // if one of the line contains all other points, the face_shape is degenerate.
                                let colinear = point_planes
                                    .into_iter()
                                    .filter(|test_plane_id| *test_plane_id != line_id)
                                    .any(|test_plane_id| {
                                        let test_plane = cut_face_shape.hyperplane(test_plane_id);
                                        points.iter().all(|point| point.classify_by(test_plane) == F::zero())
                                    });

                                // ignore degenerate (colinear) faces
                                if !colinear {
                                    boundary.push(BoundaryPolytope {
                                        hyperplane: canonically_oriented_line.clone(),
                                        points,
                                    });
                                }
                            }
                        }
                    }
                }
            }
        }

        boundary
    }

    // convert shape to connected components (counterclockwise boundary curves)
    pub fn to_boundary_curves(&self) -> Vec<Vec<Point2D<F>>> {
        let mut edges = BTreeMap::new();
        for boundary_line_segment in self.boundary_line_segments() {
            let mut points = boundary_line_segment.points;

            if points.len() != 2 {
                // TODO: return Err?
                continue;
            }

            let mut a = points.pop_first().unwrap();
            a.inner *= a.w().signum(); // positive w is needed for correct oriantation of a.wedge(&b)... why?
            let mut b = points.pop_first().unwrap();
            b.inner *= b.w().signum();

            // check if a -> b is in same direction as (clockwise!) boundary_line_segment
            let boundary_line = boundary_line_segment.hyperplane.inner.left_complement();
            let normal_ab = a.wedge(&b).inner.left_complement();
            if normal_ab.dot(boundary_line).signum() >= F::zero() {
                // ab is clockwise, we revert it.
                edges.insert(b, a);
            } else {
                edges.insert(a, b);
            }
        }

        let mut curves = Vec::with_capacity(1);

        while let Some((_first, mut next)) = edges.pop_first() {
            let mut points = Vec::with_capacity(edges.len() + 3);
            points.push(next.clone());
            while let Some(val) = edges.remove(&next) {
                points.push(val.clone());
                next = val;
            }

            if points.len() < 3 {
                curves.push(points);
                continue;
            }

            points.push(points[0].clone());
            points.push(points[1].clone());

            // remove colinear points.
            curves.push(
                points
                    .windows(3)
                    .filter_map(|window| {
                        let prev = &window[0];
                        let current = &window[1];
                        let next = &window[2];
                        if prev.inner.wedge(current.inner.clone()).wedge(next.inner.clone()).coefs[0] != F::zero() {
                            Some(current.clone())
                        } else {
                            None
                        }
                    })
                    .collect(),
            );
        }
        curves
    }

    /// Note: only works for simply-connected shape
    pub fn to_simply_connected_vec2_curve(&self) -> Vec<Vec2<f64>>
    where
        F: Integer + ToPrimitive + ToBigInt,
    {
        let mut curves = self.to_boundary_curves();
        assert!(curves.len() == 1);
        curves.pop().unwrap().into_iter().map(|pt| pt.to_vec2_f64()).collect()
    }

    /// Note: only works for simply-connected shape
    pub fn to_simply_connected_curve_f64(&self) -> Vec<ProjVec3<f64>>
    where
        F: Integer + ToPrimitive + ToBigInt,
    {
        let mut curves = self.to_boundary_curves();
        assert!(curves.len() == 1);
        curves
            .pop()
            .unwrap()
            .into_iter()
            .map(|pt| clifmath::KVec::<f64, 1, 2, 0, 1>::new(pt.inner.coefs.map(|coef| coef.to_f64().unwrap())))
            .collect()
    }

    fn extrude(&self, dim: usize, bb_size: F) -> BspTree3D<F> {
        let nodes_3d = self
            .nodes
            .iter()
            .map(|node| match node {
                BspNode::Internal(internal) => BspNode::<F, 3>::Internal(Internal {
                    splitter: internal.splitter.extrude(dim),
                    front: internal.front,
                    back: internal.back,
                }),
                BspNode::Leaf(is_inside) => BspNode::<F, 3>::Leaf(*is_inside),
            })
            .collect();
        let mut extruded = BspTree3D::new(bb_size);
        extruded.nodes = nodes_3d;
        extruded
    }

    /// extrude 2d Bsp along x; (x, y) -> (+y, +z)
    pub fn extrude_x(&self, bb_size: F) -> BspTree3D<F> {
        self.extrude(0, bb_size)
    }

    /// extrude 2d Bsp along y; (x, y) -> (+x, +z)
    pub fn extrude_y(&self, bb_size: F) -> BspTree3D<F> {
        self.extrude(1, bb_size)
    }

    /// extrude 2d Bsp along z; (x, y) -> (+x, +y)
    pub fn extrude_z(&self, bb_size: F) -> BspTree3D<F> {
        self.extrude(2, bb_size)
    }

    // -- transforms
    pub fn mirror_x(&mut self) {
        self.mirror_dim(0);
    }

    pub fn mirror_y(&mut self) {
        self.mirror_dim(1);
    }
}
