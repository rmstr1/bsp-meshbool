use crate::primitives::{Hyperplane, Point};
use crate::trait_aliases::OrderedField;
use gmath::combinatorics::binomial;
use std::collections::{HashMap, HashSet};
use std::fmt::Debug;

pub(crate) type HyperplaneIndex = usize;
pub(crate) type PointEntry<F, const DIM: usize> = (Point<F, DIM>, [HyperplaneIndex; DIM]);

#[derive(Clone, Debug, Default)]
pub struct ConvexShape<F, const DIM: usize>
where
    [(); binomial(DIM + 0 + 1, 1)]:,
    [(); binomial(DIM + 0 + 1, DIM)]:,
{
    pub(crate) insertion_index: HyperplaneIndex,
    pub(crate) hyperplanes: HashMap<HyperplaneIndex, Hyperplane<F, DIM>>,
    pub(crate) points: Vec<PointEntry<F, DIM>>, // point and intersection hyperplane indices
}

#[derive(Clone, Debug)]
pub enum SplitResult<F, const DIM: usize>
where
    [(); binomial(DIM + 0 + 1, 1)]:,
    [(); binomial(DIM + 0 + 1, DIM)]:,
{
    Front(ConvexShape<F, DIM>),
    Back(ConvexShape<F, DIM>),
    Split(ConvexShape<F, DIM>, ConvexShape<F, DIM>),
}

impl<F, const DIM: usize> SplitResult<F, DIM>
where
    [(); binomial(DIM + 0 + 1, 1)]:,
    [(); binomial(DIM + 0 + 1, DIM)]:,
{
    pub fn back(self) -> Option<ConvexShape<F, DIM>> {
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
    fn split(&self, split_hyperplane: Hyperplane<F, DIM>) -> SplitResult<F, DIM>;
}

impl<F, const DIM: usize> ConvexShape<F, DIM>
where
    F: OrderedField,
    [(); binomial(DIM + 0 + 1, 1)]:,
    [(); binomial(DIM + 0 + 1, DIM)]:,
    [(); 2_usize.pow((DIM + 0 + 1) as u32)]:,
    [(); DIM + 0 + 1 + 1]:,
    Self: Splittable<F, DIM>,
{
    pub fn new(
        insertion_index: HyperplaneIndex,
        hyperplanes: HashMap<HyperplaneIndex, Hyperplane<F, DIM>>,
        points: Vec<PointEntry<F, DIM>>,
    ) -> Self {
        Self {
            insertion_index,
            hyperplanes,
            points,
        }
    }

    pub fn n_hyperplanes(&self) -> usize {
        self.hyperplanes.len()
    }

    pub fn n_points(&self) -> usize {
        self.points.len()
    }

    pub fn point_entries(&self) -> &Vec<PointEntry<F, DIM>> {
        &self.points
    }

    pub fn points(&self) -> impl Iterator<Item = Point<F, DIM>> + '_ {
        self.points.iter().map(|(point, _)| point.clone())
    }

    pub fn hyperplane(&self, index: HyperplaneIndex) -> &Hyperplane<F, DIM> {
        &self.hyperplanes[&index]
    }

    pub fn hyperplanes(&self) -> impl Iterator<Item = (&HyperplaneIndex, &Hyperplane<F, DIM>)> + '_ {
        self.hyperplanes.iter()
    }

    pub fn hyperplane_ids(&self) -> impl Iterator<Item = &HyperplaneIndex> + '_ {
        self.hyperplanes.keys()
    }

    pub fn hyperplane_values(&self) -> impl Iterator<Item = &Hyperplane<F, DIM>> + '_ {
        self.hyperplanes.values()
    }

    pub fn contains_hyperplane_id(&self, index: HyperplaneIndex) -> bool {
        self.hyperplanes.contains_key(&index)
    }

    pub fn last_cutting_hyperplane_index(&self) -> HyperplaneIndex {
        self.insertion_index
    }

    /// prune hyperplanes that are not part of any intersection point
    pub fn prune_hyperplanes(&mut self) {
        let keep_indices: HashSet<_> = self
            .points
            .iter()
            .flat_map(|(_, hyperplane_ids)| hyperplane_ids)
            .collect();
        self.hyperplanes
            .retain(|hyperplane_id, _| keep_indices.contains(hyperplane_id));
    }

    pub fn iter_face_shapes(&self) -> impl Iterator<Item = (HyperplaneIndex, Self)> + '_ {
        let mut faces = HashMap::new();
        for (point, hyperplane_ids) in self.point_entries().iter() {
            for hyperplane_id in hyperplane_ids {
                faces
                    .entry(*hyperplane_id)
                    .and_modify(|points: &mut Vec<_>| points.push((point.clone(), *hyperplane_ids)))
                    .or_insert(vec![(point.clone(), *hyperplane_ids)]);
            }
        }
        faces.into_iter().map(|(hyperplane_id, points)| {
            let mut shape = ConvexShape::new(self.insertion_index, self.hyperplanes.clone(), points);
            shape.prune_hyperplanes();
            (hyperplane_id, shape)
        })
    }

    pub fn get_face_shape_from_hyperplane_index(&self, hyperplane_index: HyperplaneIndex) -> Option<Self> {
        if self.hyperplanes.get(&hyperplane_index).is_none() {
            return None;
        }
        let points: Vec<_> = self
            .points
            .iter()
            .filter(|(_, component_ids)| {
                component_ids
                    .iter()
                    .any(|component_id| *component_id == hyperplane_index)
            })
            .cloned()
            .collect();
        let mut polygon = ConvexShape::new(self.insertion_index, self.hyperplanes.clone(), points);
        polygon.prune_hyperplanes();
        Some(polygon)
    }

    /// intersection of face-polygons of self and other, where the faces are specified by hyperplane ids
    /// TODO: refactor into polygon struct?
    pub fn intersect_shapes_on_hyperplane(&self, other: &Self, hyperplane_id: HyperplaneIndex) -> Option<Self>
    where
        [(); binomial(DIM + 0 + 1, DIM + 0 + 1 - DIM)]:,
    {
        let mut polygon = self.get_face_shape_from_hyperplane_index(hyperplane_id)?;
        let other_polygon = other.get_face_shape_from_hyperplane_index(hyperplane_id)?;

        // dont intersect with corners or borders; they dont get the correct plane_is_canonically_oriented value...
        // TODO: what about corners from siblings for t-joint removal??
        // TODO: can same points be not-in-order, so dedup does not work?
        let mut other_points: Vec<_> = other_polygon.points().collect();
        other_points.dedup();
        if other_points.len() < DIM {
            return None;
        }

        // generate outwards facing hyperplanes for polygon:
        let other_outwards_facing_hyperplanes = other_polygon
            .hyperplanes
            .iter()
            .filter(|(test_hyperplane_id, _hyperplane)| **test_hyperplane_id != hyperplane_id)
            .filter_map(|(_test_hyperplane_id, hyperplane)| {
                other_polygon.canonically_oriented_hyperplane(hyperplane.clone())
            });

        for hyperplane in other_outwards_facing_hyperplanes {
            polygon = polygon.split(hyperplane).back()?
        }

        Some(polygon)
    }

    /// Checks if the hyperplane normal is facing out by checking if the first point that is not on the hyperplane is in front or in the back;
    /// return None if all points of the shape are on this hyperplane.
    /// Only gives the correct answer for for concave shapes with non-zero volume, and if the hyperplane does not pass through the shape.
    pub fn hyperplane_is_canonically_oriented(&self, hyperplane: &Hyperplane<F, DIM>) -> Option<bool>
    where
        [(); binomial(DIM + 0 + 1, DIM + 0 + 1 - DIM)]:,
    {
        self.points.iter().find_map(|(point, _)| {
            let classify = point.classify_by(hyperplane);
            if classify < F::zero() {
                Some(true)
            } else if classify > F::zero() {
                Some(false)
            } else {
                None
            }
        })
    }

    /// retirns None if hyperplane is not orientable wrt. points, i.e. includes all points
    pub fn canonically_oriented_hyperplane(&self, hyperplane: Hyperplane<F, DIM>) -> Option<Hyperplane<F, DIM>>
    where
        [(); binomial(DIM + 0 + 1, DIM + 0 + 1 - DIM)]:,
    {
        match self.hyperplane_is_canonically_oriented(&hyperplane) {
            Some(canonical) => {
                if canonical {
                    Some(hyperplane)
                } else {
                    // other points of this convex shape are in front of the hyperplane,
                    // therefore invert the hyperplane so its normal is pointing out of the shape
                    Some(hyperplane.inverted())
                }
            }
            None => {
                println!("WARNING: unknown orientation of hyperplane of DIM {}", DIM);
                None
            }
        }
    }
}
