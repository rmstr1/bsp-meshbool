use crate::primitives_nd::Intersect;
use crate::primitives_nd::{DualPoint, PointN};
use crate::sorted_tuple::SortedTuple;
use gmath::combinatorics::binomial;
use num_traits::{NumAssignRef, NumRef, One, Signed, Zero};
use std::collections::{HashMap, HashSet};
use std::fmt::Debug;

pub type DualPointIndex = usize;
pub type PointEntry<F, const DIM: usize> = (PointN<F, DIM>, [DualPointIndex; DIM]);

#[derive(Clone, Debug, Default)]
pub struct ConvexShapeN<F, const DIM: usize>
where
    [(); binomial(DIM + 0 + 1, 1)]:,
    [(); binomial(DIM + 0 + 1, DIM)]:,
{
    pub insertion_index: DualPointIndex,
    pub dual_points: HashMap<DualPointIndex, DualPoint<F, DIM>>,
    pub points: Vec<PointEntry<F, DIM>>, // point and intersection plane indices
}

#[derive(Clone, Debug)]
pub enum SplitResult<F, const DIM: usize>
where
    [(); binomial(DIM + 0 + 1, 1)]:,
    [(); binomial(DIM + 0 + 1, DIM)]:,
{
    Front(ConvexShapeN<F, DIM>),
    Back(ConvexShapeN<F, DIM>),
    Split(ConvexShapeN<F, DIM>, ConvexShapeN<F, DIM>),
}

impl<F, const DIM: usize> SplitResult<F, DIM>
where
    F: Clone + Signed,
    [(); binomial(DIM + 0 + 1, 1)]:,
    [(); binomial(DIM + 0 + 1, DIM)]:,
{
    pub fn back(self) -> Option<ConvexShapeN<F, DIM>> {
        match self {
            SplitResult::Front(_front) => None,
            SplitResult::Back(back) => Some(back),
            SplitResult::Split(_front, back) => Some(back),
        }
    }
}

pub trait Splittable<F, const DIM: usize>
where
    [(); binomial(DIM + 0 + 1, DIM)]:,
    [(); binomial(DIM + 0 + 1, 1)]:,
{
    fn split(&self, split_plane: DualPoint<F, DIM>, ignore_zero_volume_split: bool) -> SplitResult<F, DIM>;
}

impl<F, const DIM: usize> ConvexShapeN<F, DIM>
where
    F: Clone + NumRef + NumAssignRef + Signed + Zero + One + PartialOrd + Ord + Eq + Debug,
    [(); binomial(DIM + 0 + 1, 1)]:,
    [(); binomial(DIM + 0 + 1, DIM)]:,
    [(); 2_usize.pow((DIM + 0 + 1) as u32)]:,
    [(); DIM + 0 + 1 + 1]:,
    Self: Splittable<F, DIM>,
{
    /*pub fn bounding_box(r: F) -> Self {
        let x = vec3(F::one(), F::zero(), F::zero());
        let y = vec3(F::zero(), F::one(), F::zero());
        let z = vec3(F::zero(), F::zero(), F::one());

        let bottom = DualPoint::<F>::from_n_and_r0(-z.clone(), -z.clone() * r.clone()); // bottom at -r
        let top = DualPoint::<F>::from_n_and_r0(z.clone(), z * r.clone());
        let left = DualPoint::<F>::from_n_and_r0(-x.clone(), -x.clone() * r.clone());
        let right = DualPoint::<F>::from_n_and_r0(x.clone(), x * r.clone());
        let back = DualPoint::<F>::from_n_and_r0(-y.clone(), -y.clone() * r.clone());
        let front = DualPoint::<F>::from_n_and_r0(y.clone(), y * r.clone());

        let dual_points: HashMap<_, _> = vec![bottom, top, left, right, back, front]
            .into_iter()
            .enumerate()
            .collect();

        let point_entry = |i1: DualPointIndex, i2: DualPointIndex, i3: DualPointIndex| -> PointEntry<F> {
            (
                DualPoint::intersect(&[dual_points[&i1], dual_points[&i2], dual_points[&i3]]),
                [i1, i2, i3],
            )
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

        Self {
            insertion_index: dual_points.len(),
            dual_points,
            points,
        }
    }*/

    pub fn new(
        insertion_index: DualPointIndex,
        dual_points: HashMap<DualPointIndex, DualPoint<F, DIM>>,
        points: Vec<PointEntry<F, DIM>>,
    ) -> Self {
        Self {
            insertion_index,
            dual_points,
            points,
        }
    }

    pub fn n_dual_points(&self) -> usize {
        self.dual_points.len()
    }

    pub fn n_points(&self) -> usize {
        self.points.len()
    }

    pub fn point_entries(&self) -> &Vec<PointEntry<F, DIM>> {
        &self.points
    }

    pub fn points(&self) -> impl Iterator<Item = PointN<F, DIM>> + '_ {
        self.points.iter().map(|(point, _)| point.clone())
    }

    pub fn plane(&self, index: DualPointIndex) -> &DualPoint<F, DIM> {
        &self.dual_points[&index]
    }

    pub fn dual_points(&self) -> impl Iterator<Item = (&DualPointIndex, &DualPoint<F, DIM>)> + '_ {
        self.dual_points.iter()
    }

    pub fn plane_ids(&self) -> impl Iterator<Item = &DualPointIndex> + '_ {
        self.dual_points.keys()
    }

    pub fn plane_values(&self) -> impl Iterator<Item = &DualPoint<F, DIM>> + '_ {
        self.dual_points.values()
    }

    pub fn contains_plane_id(&self, index: DualPointIndex) -> bool {
        self.dual_points.contains_key(&index)
    }

    pub fn last_cutting_plane_index(&self) -> DualPointIndex {
        self.insertion_index
    }

    /*
    /// splits self by split_plane into SplitResult
    /// NOTE: this needs the shape to be closed to work correctly, therefore a non-closed ConvexShapeN should never be exposed by the api
    pub fn split(&self, split_plane: DualPoint<F, DIM>, ignore_zero_volume_split: bool) -> SplitResult<F, DIM>
    where
        DualPoint<F, DIM>: Intersect<DIM, IntersectionResult = PointN<F, DIM>>,
        [(); binomial(DIM + 0 + 1, DIM + 0 + 1 - DIM)]:,
    {
        let mut front_points = Vec::new();
        let mut back_points = Vec::new();
        let mut contact_points = Vec::new(); // points exactly on split plane

        let mut front_edges = HashSet::new();
        let mut back_edges = HashSet::new();

        for (point, plane_ids) in self.points.iter() {
            let classify = point.classify(&split_plane);
            if classify > F::zero() {
                // point in positive half space
                for (a, b) in [(0, 1), (1, 2), (2, 0)] {
                    front_edges.insert(SortedTuple::new(plane_ids[a], plane_ids[b]));
                }
                front_points.push((point.clone(), *plane_ids));
            } else if classify < F::zero() {
                // point in negative half space
                for (a, b) in [(0, 1), (1, 2), (2, 0)] {
                    back_edges.insert(SortedTuple::new(plane_ids[a], plane_ids[b]));
                }
                back_points.push((point.clone(), *plane_ids));
            } else {
                // point is element of split_plane
                contact_points.push((point.clone(), *plane_ids));
            }
        }

        if contact_points.is_empty() || ignore_zero_volume_split {
            if front_points.is_empty() {
                // no intersection with split_plane; all points lie in the positive half space
                return SplitResult::Back(self.clone());
            } else if back_points.is_empty() {
                // no intersection with split_plane; all points lie in the negative half space
                return SplitResult::Front(self.clone());
            }
        }

        // add a new plane to the shape
        let mut dual_points = self.dual_points.clone();
        dual_points.insert(self.insertion_index, split_plane.clone());

        // for contact_points we add all intersections,
        // but it is possible that the three dual_points intersect in a line so we need to check one edge for linear dependence first
        // TODO: use a different edge in front and back; from a plane that is part of the front/back shape (maybe needd to do this after pruning dual_points???)
        // TODO: rework this to produce less points?
        for (point, plane_ids) in contact_points {
            for (a, b) in [(0, 1), (1, 2), (2, 0)] {
                if !DualPoint::linear_dependent(&split_plane, &dual_points[&plane_ids[a]], &dual_points[&plane_ids[b]])
                {
                    if !front_points.is_empty() {
                        front_points.push((point.clone(), [plane_ids[a], plane_ids[b], self.insertion_index]));
                    }
                    back_points.push((point.clone(), [plane_ids[a], plane_ids[b], self.insertion_index]));
                }
            }
            if !front_points.is_empty() {
                front_points.push((point.clone(), plane_ids));
            }
            back_points.push((point, plane_ids));
        }

        // add new intersection points from intersected edges to front and back shapes
        for (s1_id, s2_id) in front_edges
            .intersection(&back_edges)
            .into_iter()
            .map(|edge| edge.as_tuple())
        {
            let point = DualPoint::intersect(&dual_points[&s1_id], &dual_points[&s2_id], &split_plane);
            front_points.push((point.clone(), [s1_id, s2_id, self.insertion_index]));
            back_points.push((point, [s1_id, s2_id, self.insertion_index]));
        }

        // construct new shapes; todo: reuse self more efficiently
        let mut front = ConvexShapeN::new(self.insertion_index + 1, dual_points.clone(), front_points);
        let mut back = ConvexShapeN::new(self.insertion_index + 1, dual_points, back_points);

        // dual_points that dont show up as part of any intersection point can be pruned;
        front.prune_dual_points();
        back.prune_dual_points();

        SplitResult::Split(front, back)
    }
    */

    /// prune dual_points that are not part of any intersection point
    pub fn prune_dual_points(&mut self) {
        let keep_indices: HashSet<_> = self.points.iter().flat_map(|(_, plane_ids)| plane_ids).collect();
        self.dual_points.retain(|plane_id, _| keep_indices.contains(plane_id));
    }

    pub fn iter_face_polygons(&self) -> impl Iterator<Item = (DualPointIndex, Self)> + '_ {
        let mut faces = HashMap::new();
        for (point, plane_ids) in self.point_entries().iter() {
            for plane_id in plane_ids {
                faces
                    .entry(*plane_id)
                    .and_modify(|points: &mut Vec<_>| points.push((point.clone(), *plane_ids)))
                    .or_insert(vec![(point.clone(), *plane_ids)]);
            }
        }
        faces.into_iter().map(|(plane_id, points)| {
            let mut shape = ConvexShapeN::new(self.insertion_index, self.dual_points.clone(), points);
            shape.prune_dual_points();
            (plane_id, shape)
        })
    }

    pub fn get_face_polygon_from_plane_index(&self, plane_index: DualPointIndex) -> Option<Self> {
        if self.dual_points.get(&plane_index).is_none() {
            return None;
        }
        let points: Vec<_> = self
            .points
            .iter()
            .filter(|(_, component_ids)| component_ids.iter().any(|component_id| *component_id == plane_index))
            .cloned()
            .collect();
        let mut polygon = ConvexShapeN::new(self.insertion_index, self.dual_points.clone(), points);
        polygon.prune_dual_points();
        Some(polygon)
    }

    /// intersection of face-polygons of self and other, where the faces are specified by plane ids
    /// TODO: refactor into polygon struct?
    pub fn intersect_shapes_on_plane(&self, other: &Self, plane_id: DualPointIndex) -> Option<Self>
    where
        [(); binomial(DIM + 0 + 1, DIM + 0 + 1 - DIM)]:,
    {
        let mut self_polygon = self.get_face_polygon_from_plane_index(plane_id)?;
        let other_polygon = other.get_face_polygon_from_plane_index(plane_id)?;

        // generate outwards facing dual_points for self_polygon:
        let other_outwards_facing_dual_points = other_polygon
            .dual_points
            .iter()
            .filter(|(test_plane_id, _plane)| **test_plane_id != plane_id)
            .map(|(_test_plane_id, plane)| {
                if other_polygon.is_canonically_oriented(plane) {
                    plane.clone()
                } else {
                    // other points of this convex shape are in front of the plane,
                    // therefore invert the plane so its normal is pointing out of the shape
                    plane.clone().inverse()
                }
            });

        for plane in other_outwards_facing_dual_points {
            self_polygon = self_polygon.split(plane, false).back()?
        }

        Some(self_polygon)
    }

    /// Checks if the plane normal is facing out by checking if the first point that is not on the plane is in front or in the back;
    /// defautls to true
    /// Only gives the correct answer for for concave shapes with non-zero volume, and if the plane does not pass through the shape.
    pub fn is_canonically_oriented(&self, plane: &DualPoint<F, DIM>) -> bool
    where
        [(); binomial(DIM + 0 + 1, DIM + 0 + 1 - DIM)]:,
    {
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
