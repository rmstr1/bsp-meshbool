use crate::plane::Plane;
use crate::point::Point;
use crate::sorted_tuple::SortedTuple;
use crate::vec3::Vec3;
use num_traits::{AsPrimitive, PrimInt, Signed};
use std::collections::{HashMap, HashSet};

pub type PlaneIndex = usize;
type PointEntry<F> = (Point<F>, (PlaneIndex, PlaneIndex, PlaneIndex));

#[derive(Clone, Debug, Default)]
pub struct ConvexShape<F>
where
    F: PrimInt + Signed + std::hash::Hash,
{
    insertion_index: PlaneIndex,
    planes: HashMap<PlaneIndex, Plane<F>>,
    points: Vec<PointEntry<F>>, // point and intersection plane indices
}

#[derive(Clone, Debug)]
pub enum SplitResult<F>
where
    F: PrimInt + Signed + std::hash::Hash,
{
    Front(ConvexShape<F>),
    Back(ConvexShape<F>),
    Split(ConvexShape<F>, ConvexShape<F>),
}

impl<F> SplitResult<F>
where
    F: PrimInt + Signed + std::hash::Hash,
{
    pub fn back(self) -> Option<ConvexShape<F>> {
        match self {
            SplitResult::Front(_front) => None,
            SplitResult::Back(back) => Some(back),
            SplitResult::Split(_front, back) => Some(back),
        }
    }
}

impl<F> ConvexShape<F>
where
    F: PrimInt + Signed + std::hash::Hash + AsPrimitive<f64> + core::fmt::Debug,
{
    pub fn bounding_box(r: F, z_offset: F) -> ConvexShape<F> {
        let _0 = F::zero();
        let _1 = F::one();

        let bottom = Plane::<F>::new_n_r0((_0, _0, -_1), (_0, _0, z_offset)); // bottom at z = z_offset,
        let top = Plane::<F>::new_n_r0((_0, _0, _1), (_0, _0, (r + r) + z_offset));
        let left = Plane::<F>::new_n_r0((-_1, _0, _0), (-r, _0, _0));
        let right = Plane::<F>::new_n_r0((_1, _0, _0), (r, _0, _0));
        let back = Plane::<F>::new_n_r0((_0, -_1, _0), (_0, -r, _0));
        let front = Plane::<F>::new_n_r0((_0, _1, _0), (_0, r, _0));

        let planes: HashMap<_, _> = vec![bottom, top, left, right, back, front]
            .into_iter()
            .enumerate()
            .collect();

        let point_entry = |i1: PlaneIndex, i2: PlaneIndex, i3: PlaneIndex| -> PointEntry<F> {
            (Plane::intersect(planes[&i1], planes[&i2], planes[&i3]), (i1, i2, i3))
        };

        let mut points = Vec::new();
        points.push(point_entry(0, 2, 4));
        points.push(point_entry(0, 2, 5));
        points.push(point_entry(0, 3, 4));
        points.push(point_entry(0, 3, 5));
        points.push(point_entry(1, 2, 4));
        points.push(point_entry(1, 2, 5));
        points.push(point_entry(1, 3, 4));
        points.push(point_entry(1, 3, 5));

        ConvexShape {
            insertion_index: planes.len(),
            planes,
            points,
        }
    }

    fn new(
        insertion_index: PlaneIndex,
        planes: HashMap<PlaneIndex, Plane<F>>,
        points: Vec<PointEntry<F>>,
    ) -> ConvexShape<F> {
        ConvexShape {
            insertion_index,
            planes,
            points,
        }
    }

    pub fn n_planes(&self) -> usize {
        self.planes.len()
    }

    pub fn n_points(&self) -> usize {
        self.points.len()
    }

    pub fn point_entries(&self) -> &Vec<PointEntry<F>> {
        &self.points
    }

    pub fn points(&self) -> Vec<Point<F>> {
        self.points.iter().map(|(point, _)| *point).collect()
    }

    pub fn plane(&self, index: PlaneIndex) -> &Plane<F> {
        &self.planes[&index]
    }

    pub fn contains_plane_id(&self, index: PlaneIndex) -> bool {
        self.planes.contains_key(&index)
    }

    pub fn last_cutting_plane_index(&self) -> PlaneIndex {
        self.insertion_index
    }

    /// splits self by split_plane into (Option<front>, Option<back>)
    /// NOTE: this needs the shape to be closed to work correctly, therefore a non-closed ConvexShape should ever be exposed by the api
    pub fn split(&self, split_plane: Plane<F>) -> SplitResult<F> {
        let mut front_points = Vec::new();
        let mut back_points = Vec::new();
        let mut contact_points = Vec::new(); // points exactly on split plane

        let mut front_edges = HashSet::new();
        let mut back_edges = HashSet::new();

        for &(point, plane_indices) in self.points.iter() {
            let classify = point.classify(split_plane);
            if classify > F::zero() {
                // point in positive half space
                front_edges.insert(SortedTuple::new(plane_indices.0, plane_indices.1));
                front_edges.insert(SortedTuple::new(plane_indices.1, plane_indices.2));
                front_edges.insert(SortedTuple::new(plane_indices.2, plane_indices.0));
                front_points.push((point, plane_indices));
            } else if classify < F::zero() {
                // point in negative half space
                back_edges.insert(SortedTuple::new(plane_indices.0, plane_indices.1));
                back_edges.insert(SortedTuple::new(plane_indices.1, plane_indices.2));
                back_edges.insert(SortedTuple::new(plane_indices.2, plane_indices.0));
                back_points.push((point, plane_indices));
            } else {
                // point is element of split_plane
                contact_points.push((point, plane_indices));
            }
        }

        if back_points.is_empty() {
            // no intersection with split_plane; all points lie in the positive half space
            return SplitResult::Front(self.clone());
        } else if front_points.is_empty() {
            // no intersection with split_plane; all points lie in the negative half space
            return SplitResult::Back(self.clone());
        }

        // add a new plane to the shape
        let mut planes = self.planes.clone();
        planes.insert(self.insertion_index, split_plane);

        // for contact_points we add all intersections,
        // but it is possible that the three planes intersect in a line so we need to check one edge for linear dependence first
        // TODO: use a different edge in front and back; from a plane that is part of the front/back shape (maybe needd to do this after pruning planes???)
        // TODO: rework this to produce less points?
        for (point, s_ids) in contact_points {
            if !Plane::linear_dependent(split_plane, planes[&s_ids.0], planes[&s_ids.1]) {
                front_points.push((point, (s_ids.0, s_ids.1, self.insertion_index)));
                back_points.push((point, (s_ids.0, s_ids.1, self.insertion_index)));
            }
            if !Plane::linear_dependent(split_plane, planes[&s_ids.1], planes[&s_ids.2]) {
                front_points.push((point, (s_ids.1, s_ids.2, self.insertion_index)));
                back_points.push((point, (s_ids.1, s_ids.2, self.insertion_index)));
            }
            if !Plane::linear_dependent(split_plane, planes[&s_ids.2], planes[&s_ids.0]) {
                front_points.push((point, (s_ids.2, s_ids.0, self.insertion_index)));
                back_points.push((point, (s_ids.2, s_ids.0, self.insertion_index)));
            }
            front_points.push((point, s_ids));
            back_points.push((point, s_ids));
        }

        // add new intersection points from intersected edges
        for (s1_id, s2_id) in front_edges
            .intersection(&back_edges)
            .into_iter()
            .map(|edge| edge.as_tuple())
        {
            let point = Plane::intersect(planes[&s1_id], planes[&s2_id], split_plane);
            front_points.push((point, (s1_id, s2_id, self.insertion_index)));
            back_points.push((point, (s1_id, s2_id, self.insertion_index)));
        }

        // construct new shapes; todo: reuse self more efficiently
        let mut front = ConvexShape::new(self.insertion_index + 1, planes.clone(), front_points);
        let mut back = ConvexShape::new(self.insertion_index + 1, planes, back_points);

        // planes that dont show up as part of any intersection point can be pruned;
        front.prune_planes();
        back.prune_planes();

        SplitResult::Split(front, back)
    }

    /// prune planes that are not part of any intersection point
    pub fn prune_planes(&mut self) {
        let keep_indices: HashSet<_> = self
            .points
            .iter()
            .flat_map(|(_, (s1_id, s2_id, s3_id))| [s1_id, s2_id, s3_id])
            .collect();
        self.planes.retain(|plane_id, _| keep_indices.contains(plane_id));
    }

    pub fn get_face_polygons(&self) -> HashMap<PlaneIndex, ConvexShape<F>> {
        let mut faces = HashMap::new();
        for (point, point_planes) in self.point_entries().iter() {
            faces
                .entry(point_planes.0)
                .and_modify(|points: &mut Vec<_>| points.push((*point, *point_planes)))
                .or_insert(vec![(*point, *point_planes)]);
            faces
                .entry(point_planes.1)
                .and_modify(|points: &mut Vec<_>| points.push((*point, *point_planes)))
                .or_insert(vec![(*point, *point_planes)]);
            faces
                .entry(point_planes.2)
                .and_modify(|points: &mut Vec<_>| points.push((*point, *point_planes)))
                .or_insert(vec![(*point, *point_planes)]);
        }
        faces
            .into_iter()
            .map(|(plane_id, points)| {
                let mut shape = ConvexShape::new(self.insertion_index, self.planes.clone(), points);
                shape.prune_planes();
                (plane_id, shape)
            })
            .collect()
    }

    pub fn get_face_polygon_from_plane_index(&self, plane_index: PlaneIndex) -> Option<ConvexShape<F>> {
        if self.planes.get(&plane_index).is_none() {
            return None;
        }
        let points: Vec<_> = self
            .points
            .iter()
            .filter(|(_, (s1_id, s2_id, s3_id))| {
                *s1_id == plane_index || *s2_id == plane_index || *s3_id == plane_index
            })
            .copied()
            .collect();
        let mut polygon = ConvexShape::new(self.insertion_index, self.planes.clone(), points);
        polygon.prune_planes();
        Some(polygon)
    }

    /// test collision by testing for a separating axis
    /// Note: shapes that share the same plane count as non-colliding.
    /// Note: intersect always returns false when self is degenerate (0-volume)
    /// Note: this test is ONLY for when self is a polygon and other_points lie on the same plane as this polygon(=polygon_plane)
    /// TODO: refactor into polygon struce
    pub fn polygon_collides_with_point_set(&self, other_points: &[Point<F>], polygon_plane: PlaneIndex) -> bool {
        // collision if it does not contain any plane that separates self.points and other_points
        !self
            .planes
            .iter()
            .filter(|(plane_id, _plane)| **plane_id != polygon_plane)
            .any(|(_plane_id, plane)| {
                // classify the first point not on the plane; all other points of self are on this side since self is convex.
                let a = self
                    .points
                    .iter()
                    .find_map(|(point, _)| {
                        let classify = point.classify(*plane);
                        if classify != F::zero() {
                            Some(classify)
                        } else {
                            None
                        }
                    })
                    .unwrap_or(F::zero());
                // check if all other_points are either on- or on the other side of the plane
                other_points
                    .iter()
                    .map(|point| point.classify(*plane))
                    .all(|classify| classify == F::zero() || classify != a)
            })
    }

    /// cut polygons that ie on the same polygon_plane
    /// TODO: refactor into polygon struce
    pub fn cut_by_polygon_on_plane(&self, other: &ConvexShape<F>, polygon_plane: PlaneIndex) -> Option<ConvexShape<F>> {
        let mut self_polygon = self.get_face_polygon_from_plane_index(polygon_plane)?;
        let other_polygon = other.get_face_polygon_from_plane_index(polygon_plane)?;

        // generate outwards facing planes for self_polygon:
        let other_outwards_facing_planes = other_polygon
            .planes
            .iter()
            .filter(|(plane_id, _plane)| **plane_id != polygon_plane)
            .map(|(_plane_id, plane)| {
                if other_polygon
                    .points
                    .iter()
                    .any(|(point, _)| point.classify(*plane) > F::zero())
                {
                    // other points of this convex shape are in front of the plane,
                    // therefore invert the plane so its normal is pointing out of the shape
                    plane.inverted()
                } else {
                    *plane
                }
            });

        for plane in other_outwards_facing_planes {
            self_polygon = self_polygon.split(plane).back()?
        }

        Some(self_polygon)
    }

    /// Finds all edges in nlogn amortized time;
    pub fn edges(&self) -> Vec<(Point<F>, Point<F>)> {
        let mut tuples: Vec<_> = self
            .points
            .iter()
            .flat_map(|(point, plane_indices)| {
                [
                    (SortedTuple::new(plane_indices.0, plane_indices.1), *point),
                    (SortedTuple::new(plane_indices.1, plane_indices.2), *point),
                    (SortedTuple::new(plane_indices.2, plane_indices.0), *point),
                ]
            })
            .collect();

        tuples.sort_unstable_by_key(|(plane_indices, _)| *plane_indices);

        tuples
            .windows(2) // TODO: once it is stable use array_windows::<2>
            .filter_map(|window| {
                let a = window[0];
                let b = window[1];
                if a.0 == b.0 {
                    Some((a.1, b.1))
                } else {
                    None
                }
            })
            .collect()
    }

    pub fn calc_center_f64(&self) -> Vec3<f64> {
        self.point_entries()
            .iter()
            .map(|(pt, _)| Vec3::new(pt.x.as_(), pt.y.as_(), pt.z.as_()) / pt.w.as_())
            .fold(Vec3::new(0.0, 0.0, 0.0), |acc, v| acc + v)
            / self.point_entries().len().as_()
    }
}
