use crate::bsp_tree::{BoundaryPolytope, BspTree};
use crate::bsp_tree_node::{Internal, Node};
use crate::convex_shape_2d::ConvexShape2D;
use crate::primitives_2d::{Line2D, Point2D};
use gmath::vec3::ProjVec3;
use num_integer::Integer;
use num_traits::{NumAssignRef, NumRef, One, Signed, Zero};
use std::collections::{BTreeSet, HashMap};
use std::fmt::Debug;

pub type BspTree2D<F> = BspTree<F, 2>;

impl<F> BspTree2D<F>
where
    F: Clone + NumRef + NumAssignRef + Signed + Zero + One + PartialOrd + Ord + Eq + Debug,
{
    pub fn new(r_bounding_box: F) -> Self {
        BspTree {
            bounding_shape: ConvexShape2D::bounding_box(r_bounding_box),
            nodes: vec![Node::Leaf(true)],
        }
    }

    pub fn translate(&mut self, x: F, y: F) {
        for node in self.nodes.iter_mut() {
            match node {
                Node::Internal(node) => node.splitter.translate([x.clone(), y.clone()]),
                Node::Leaf(_) => (),
            }
        }
    }

    pub fn from_vert_loop(bb_size: F, verts: &[ProjVec3<F>]) -> Self
    where
        F: Integer,
    {
        assert!(verts.len() > 2);
        let mut bsp = Self::new(bb_size);

        let mut positive_w_verts: Vec<_> = verts.iter().map(|v| v.clone() * v.w().signum()).collect();
        positive_w_verts.push(positive_w_verts[0].clone());

        for window in positive_w_verts.windows(2) {
            let a = window[0].clone();
            let b = window[1].clone();

            let mut line = Line2D {
                inner: b.clone().wedge(a.clone()), // if the points are given counterclockwise; the normal of a ^ b is pointing in; therefore use b ^ a.
            };

            if line.x() == &F::zero() && line.y() == &F::zero() {
                // discard degenerate face
                continue;
            }

            line.simplify_integer_coefs();

            let pts = vec![Point2D::from_projvec3(a), Point2D::from_projvec3(b)];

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
                Node::Internal(internal) => {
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
                Node::Leaf(_) => {
                    let front_id = self.nodes.len();
                    let back_id = front_id + 1;
                    self.nodes.push(Node::Leaf(false)); // front leaf is outside by convention
                    self.nodes.push(Node::Leaf(true)); // back leaf is inside by convention
                    self.nodes[node_id] = Node::Internal(Internal {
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
    pub fn boundary_line_segments(&self) -> Vec<BoundaryPolytope<F, 2>> {
        let leaf_shapes_cache: HashMap<_, _> = self.iter_leafs_with_shapes().collect();
        let mut boundary = Vec::<BoundaryPolytope<F, 2>>::new();

        // collect all  polygons
        for (node_id, shape, sibling_mapping) in self
            .iter_shapes_with_sibling_mapping()
            .filter(|(node_id, _shape, _sibling_mapping)| self.nodes[*node_id].is_leaf_inside())
        {
            for (line_id, face_shape) in shape.iter_face_shapes() {
                let line = shape.hyperplane(line_id).clone();

                let canonically_oriented_line = match shape.plane_is_canonically_oriented(&line) {
                    Some(canonical) => {
                        if canonical {
                            line.clone()
                        } else {
                            line.clone().inverse()
                        }
                    }
                    None => {
                        println!("zero-area shape");
                        line.clone()
                    }
                };

                if line_id < self.bounding_shape().n_hyperplanes() {
                    // extra checks for planes that are part of the bounding shape since they are not inserted into the sibling_mapping.
                    boundary.push(BoundaryPolytope {
                        node_id,
                        sibling_node_id: None,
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
                    for (sibling_outer_leaf_id, sibling_outer_leaf_shape) in sibling_outer_leaf_shapes.iter() {
                        if let Some(cut_face_shape) =
                            face_shape.intersect_shapes_on_hyperplane(sibling_outer_leaf_shape, line_id, true)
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
                                        node_id,
                                        sibling_node_id: Some(*sibling_outer_leaf_id),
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
}
