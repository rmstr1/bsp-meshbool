use crate::plane::Plane;
use crate::point::Point;
use crate::sorted_tuple::SortedTuple;
use num_traits::{AsPrimitive, PrimInt, Signed};
use std::collections::{HashMap, HashSet};
use std::fmt::Debug;
use std::hash::Hash;

pub type PlaneIndex = usize;
type PointEntry<F> = (Point<F>, [PlaneIndex; 3]);

#[derive(Clone, Debug, Default)]
pub struct ConvexShape<F> {
    insertion_index: PlaneIndex,
    planes: HashMap<PlaneIndex, Plane<F>>,
    points: Vec<PointEntry<F>>, // point and intersection plane indices
}

#[derive(Clone, Debug)]
pub enum SplitResult<F> {
    Front(ConvexShape<F>),
    Back(ConvexShape<F>),
    Split(ConvexShape<F>, ConvexShape<F>),
}

impl<F> SplitResult<F>
where
    F: PrimInt + Signed + Hash,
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
    F: PrimInt + Signed + AsPrimitive<f64> + Hash + Debug,
{
    pub fn bounding_box(r: F, z_offset: F) -> ConvexShape<F> {
        let _0 = F::zero();
        let _1 = F::one();

        let bottom = Plane::<F>::from_n_and_r0((_0, _0, -_1), (_0, _0, z_offset)); // bottom at z = z_offset,
        let top = Plane::<F>::from_n_and_r0((_0, _0, _1), (_0, _0, (r + r) + z_offset));
        let left = Plane::<F>::from_n_and_r0((-_1, _0, _0), (-r, _0, _0));
        let right = Plane::<F>::from_n_and_r0((_1, _0, _0), (r, _0, _0));
        let back = Plane::<F>::from_n_and_r0((_0, -_1, _0), (_0, -r, _0));
        let front = Plane::<F>::from_n_and_r0((_0, _1, _0), (_0, r, _0));

        let planes: HashMap<_, _> = vec![bottom, top, left, right, back, front]
            .into_iter()
            .enumerate()
            .collect();

        let point_entry = |i1: PlaneIndex, i2: PlaneIndex, i3: PlaneIndex| -> PointEntry<F> {
            (Plane::intersect(planes[&i1], planes[&i2], planes[&i3]), [i1, i2, i3])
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

    pub fn points(&self) -> impl Iterator<Item = Point<F>> + '_ {
        self.points.iter().map(|(point, _)| *point)
    }

    pub fn plane(&self, index: PlaneIndex) -> &Plane<F> {
        &self.planes[&index]
    }

    pub fn planes(&self) -> impl Iterator<Item = &Plane<F>> + '_ {
        self.planes.values()
    }

    pub fn contains_plane_id(&self, index: PlaneIndex) -> bool {
        self.planes.contains_key(&index)
    }

    pub fn last_cutting_plane_index(&self) -> PlaneIndex {
        self.insertion_index
    }

    /// splits self by split_plane into SplitResult
    /// NOTE: this needs the shape to be closed to work correctly, therefore a non-closed ConvexShape should never be exposed by the api
    pub fn split(&self, split_plane: Plane<F>) -> SplitResult<F> {
        let mut front_points = Vec::new();
        let mut back_points = Vec::new();
        let mut contact_points = Vec::new(); // points exactly on split plane

        let mut front_edges = HashSet::new();
        let mut back_edges = HashSet::new();

        for &(point, plane_ids) in self.points.iter() {
            let classify = point.classify(&split_plane);
            if classify > F::zero() {
                // point in positive half space
                for (a, b) in [(0, 1), (1, 2), (2, 0)] {
                    front_edges.insert(SortedTuple::new(plane_ids[a], plane_ids[b]));
                }
                front_points.push((point, plane_ids));
            } else if classify < F::zero() {
                // point in negative half space
                for (a, b) in [(0, 1), (1, 2), (2, 0)] {
                    back_edges.insert(SortedTuple::new(plane_ids[a], plane_ids[b]));
                }
                back_points.push((point, plane_ids));
            } else {
                // point is element of split_plane
                contact_points.push((point, plane_ids));
            }
        }

        if contact_points.is_empty() {
            if back_points.is_empty() {
                // no intersection with split_plane; all points lie in the positive half space
                return SplitResult::Front(self.clone());
            } else if front_points.is_empty() {
                // no intersection with split_plane; all points lie in the negative half space
                return SplitResult::Back(self.clone());
            }
        }

        // add a new plane to the shape
        let mut planes = self.planes.clone();
        planes.insert(self.insertion_index, split_plane);

        // for contact_points we add all intersections,
        // but it is possible that the three planes intersect in a line so we need to check one edge for linear dependence first
        // TODO: use a different edge in front and back; from a plane that is part of the front/back shape (maybe needd to do this after pruning planes???)
        // TODO: rework this to produce less points?
        for (point, plane_ids) in contact_points {
            for (a, b) in [(0, 1), (1, 2), (2, 0)] {
                if !Plane::linear_dependent(split_plane, planes[&plane_ids[a]], planes[&plane_ids[b]]) {
                    front_points.push((point, [plane_ids[a], plane_ids[b], self.insertion_index]));
                    back_points.push((point, [plane_ids[a], plane_ids[b], self.insertion_index]));
                }
            }
            front_points.push((point, plane_ids));
            back_points.push((point, plane_ids));
        }

        // add new intersection points from intersected edges
        for (s1_id, s2_id) in front_edges
            .intersection(&back_edges)
            .into_iter()
            .map(|edge| edge.as_tuple())
        {
            let point = Plane::intersect(planes[&s1_id], planes[&s2_id], split_plane);
            front_points.push((point, [s1_id, s2_id, self.insertion_index]));
            back_points.push((point, [s1_id, s2_id, self.insertion_index]));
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
        let keep_indices: HashSet<_> = self.points.iter().flat_map(|(_, plane_ids)| plane_ids).collect();
        self.planes.retain(|plane_id, _| keep_indices.contains(plane_id));
    }

    pub fn iter_face_polygons(&self) -> impl Iterator<Item = (PlaneIndex, ConvexShape<F>)> + '_ {
        let mut faces = HashMap::new();
        for (point, plane_ids) in self.point_entries().iter() {
            for plane_id in plane_ids {
                faces
                    .entry(*plane_id)
                    .and_modify(|points: &mut Vec<_>| points.push((*point, *plane_ids)))
                    .or_insert(vec![(*point, *plane_ids)]);
            }
        }
        faces.into_iter().map(|(plane_id, points)| {
            let mut shape = ConvexShape::new(self.insertion_index, self.planes.clone(), points);
            shape.prune_planes();
            (plane_id, shape)
        })
    }

    pub fn get_face_polygon_from_plane_index(&self, plane_index: PlaneIndex) -> Option<ConvexShape<F>> {
        if self.planes.get(&plane_index).is_none() {
            return None;
        }
        let points: Vec<_> = self
            .points
            .iter()
            .filter(|(_, [s1_id, s2_id, s3_id])| {
                *s1_id == plane_index || *s2_id == plane_index || *s3_id == plane_index
            })
            .copied()
            .collect();
        let mut polygon = ConvexShape::new(self.insertion_index, self.planes.clone(), points);
        polygon.prune_planes();
        Some(polygon)
    }

    /// intersection of face-polygons of self and other, where the faces are specified by plane ids
    /// TODO: refactor into polygon struct?
    pub fn cut_face_polygons(
        &self,
        other: &ConvexShape<F>,
        self_plane_id: PlaneIndex,
        othe_plane_id: PlaneIndex,
    ) -> Option<ConvexShape<F>> {
        let mut self_polygon = self.get_face_polygon_from_plane_index(self_plane_id)?;
        let other_polygon = other.get_face_polygon_from_plane_index(othe_plane_id)?;

        // generate outwards facing planes for self_polygon:
        let other_outwards_facing_planes = other_polygon
            .planes
            .iter()
            .filter(|(plane_id, _plane)| **plane_id != othe_plane_id)
            .map(|(_plane_id, plane)| {
                if other_polygon.plane_normal_facing_out(plane) {
                    *plane
                } else {
                    // other points of this convex shape are in front of the plane,
                    // therefore invert the plane so its normal is pointing out of the shape
                    plane.inverse()
                }
            });

        for plane in other_outwards_facing_planes {
            self_polygon = self_polygon.split(plane).back()?
        }

        Some(self_polygon)
    }

    pub fn cut_polygon_by_shape(&self, other: &ConvexShape<F>, polygon_plane_id: PlaneIndex) -> Option<ConvexShape<F>> {
        let mut self_polygon = self.get_face_polygon_from_plane_index(polygon_plane_id)?;

        // generate outwards facing planes for self_polygon:
        let other_outwards_facing_planes = other
            .planes
            .iter()
            .filter(|(plane_id, _plane)| **plane_id != polygon_plane_id)
            .map(|(_plane_id, plane)| {
                if other.plane_normal_facing_out(plane) {
                    *plane
                } else {
                    // other points of this convex shape are in front of the plane,
                    // therefore invert the plane so its normal is pointing out of the shape
                    plane.inverse()
                }
            });

        for plane in other_outwards_facing_planes {
            self_polygon = self_polygon.split(plane).back()?
        }

        Some(self_polygon)
    }

    /// Checks if the plane normal is facing out by checking if the first point that is not on the plane is in front or in the back;
    /// defautls to true
    /// Only gives the correct answer for for concave shapes with non-zero volume, and if the plane does not pass through the shape.
    pub(crate) fn plane_normal_facing_out(&self, plane: &Plane<F>) -> bool {
        self.points
            .iter()
            .find_map(|(point, _)| {
                let classify = point.classify(plane);
                if classify < F::zero() {
                    Some(true)
                } else if classify > F::zero() {
                    Some(false)
                } else {
                    None
                }
            })
            .unwrap_or(true)
    }
}
