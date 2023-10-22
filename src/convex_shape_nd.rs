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
    pub points: Vec<PointEntry<F, DIM>>, // point and intersection dual_point indices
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
    fn split(&self, split_dual_point: DualPoint<F, DIM>, ignore_zero_volume_split: bool) -> SplitResult<F, DIM>;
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

    pub fn dual_point(&self, index: DualPointIndex) -> &DualPoint<F, DIM> {
        &self.dual_points[&index]
    }

    pub fn dual_points(&self) -> impl Iterator<Item = (&DualPointIndex, &DualPoint<F, DIM>)> + '_ {
        self.dual_points.iter()
    }

    pub fn dual_point_ids(&self) -> impl Iterator<Item = &DualPointIndex> + '_ {
        self.dual_points.keys()
    }

    pub fn dual_point_values(&self) -> impl Iterator<Item = &DualPoint<F, DIM>> + '_ {
        self.dual_points.values()
    }

    pub fn contains_dual_point_id(&self, index: DualPointIndex) -> bool {
        self.dual_points.contains_key(&index)
    }

    pub fn last_cutting_dual_point_index(&self) -> DualPointIndex {
        self.insertion_index
    }

    /// prune dual_points that are not part of any intersection point
    pub fn prune_dual_points(&mut self) {
        let keep_indices: HashSet<_> = self
            .points
            .iter()
            .flat_map(|(_, dual_point_ids)| dual_point_ids)
            .collect();
        self.dual_points
            .retain(|dual_point_id, _| keep_indices.contains(dual_point_id));
    }

    pub fn iter_face_polygons(&self) -> impl Iterator<Item = (DualPointIndex, Self)> + '_ {
        let mut faces = HashMap::new();
        for (point, dual_point_ids) in self.point_entries().iter() {
            for dual_point_id in dual_point_ids {
                faces
                    .entry(*dual_point_id)
                    .and_modify(|points: &mut Vec<_>| points.push((point.clone(), *dual_point_ids)))
                    .or_insert(vec![(point.clone(), *dual_point_ids)]);
            }
        }
        faces.into_iter().map(|(dual_point_id, points)| {
            let mut shape = ConvexShapeN::new(self.insertion_index, self.dual_points.clone(), points);
            shape.prune_dual_points();
            (dual_point_id, shape)
        })
    }

    pub fn get_face_shape_from_dual_point_index(&self, dual_point_index: DualPointIndex) -> Option<Self> {
        if self.dual_points.get(&dual_point_index).is_none() {
            return None;
        }
        let points: Vec<_> = self
            .points
            .iter()
            .filter(|(_, component_ids)| {
                component_ids
                    .iter()
                    .any(|component_id| *component_id == dual_point_index)
            })
            .cloned()
            .collect();
        let mut polygon = ConvexShapeN::new(self.insertion_index, self.dual_points.clone(), points);
        polygon.prune_dual_points();
        Some(polygon)
    }

    /// intersection of face-polygons of self and other, where the faces are specified by dual_point ids
    /// TODO: refactor into polygon struct?
    pub fn intersect_shapes_on_dual_point(&self, other: &Self, dual_point_id: DualPointIndex) -> Option<Self>
    where
        [(); binomial(DIM + 0 + 1, DIM + 0 + 1 - DIM)]:,
    {
        let mut self_polygon = self.get_face_shape_from_dual_point_index(dual_point_id)?;
        let other_polygon = other.get_face_shape_from_dual_point_index(dual_point_id)?;

        // generate outwards facing dual_points for self_polygon:
        let other_outwards_facing_dual_points = other_polygon
            .dual_points
            .iter()
            .filter(|(test_dual_point_id, _dual_point)| **test_dual_point_id != dual_point_id)
            .map(|(_test_dual_point_id, dual_point)| {
                if other_polygon.is_canonically_oriented(dual_point) {
                    dual_point.clone()
                } else {
                    // other points of this convex shape are in front of the dual_point,
                    // therefore invert the dual_point so its normal is pointing out of the shape
                    dual_point.clone().inverse()
                }
            });

        for dual_point in other_outwards_facing_dual_points {
            self_polygon = self_polygon.split(dual_point, false).back()?
        }

        Some(self_polygon)
    }

    /// Checks if the dual_point normal is facing out by checking if the first point that is not on the dual_point is in front or in the back;
    /// defautls to true
    /// Only gives the correct answer for for concave shapes with non-zero volume, and if the dual_point does not pass through the shape.
    pub fn is_canonically_oriented(&self, dual_point: &DualPoint<F, DIM>) -> bool
    where
        [(); binomial(DIM + 0 + 1, DIM + 0 + 1 - DIM)]:,
    {
        self.points
            .iter()
            .find_map(|(point, _)| {
                let classify = point.classify(dual_point);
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
