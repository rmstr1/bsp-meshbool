use crate::convex_shape::{ConvexShape, HyperplaneIndex, PointEntry, SplitResult, Splittable};
use crate::primitives::Hyperplane;
use crate::primitives::Intersect;
use crate::primitives_3d::Plane3D;
use crate::sorted_tuple::SortedTuple;
use gmath::vec3::vec3;
use num_traits::{NumAssignRef, NumRef, One, Signed, Zero};
use std::collections::{HashMap, HashSet};
use std::fmt::Debug;

pub type ConvexShape3D<F> = ConvexShape<F, 3>;

impl<F> Splittable<F, 3> for ConvexShape3D<F>
where
    F: Clone + NumRef + NumAssignRef + Signed + Zero + One + PartialOrd + Ord + Eq + Debug,
{
    /// splits self by split_plane into SplitResult
    /// NOTE: this needs the shape to be closed to work correctly, therefore a non-closed ConvexShape should never be exposed by the api
    fn split(&self, split_plane: Hyperplane<F, 3>, ignore_zero_volume_split: bool) -> SplitResult<F, 3> {
        let mut front_points = Vec::new();
        let mut back_points = Vec::new();
        let mut contact_points = Vec::new(); // points exactly on split plane

        let mut front_edges = HashSet::new();
        let mut back_edges = HashSet::new();

        for (point, plane_ids) in self.points.iter() {
            let classify = point.classify_by(&split_plane);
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
        let mut hyperplanes = self.hyperplanes.clone();
        hyperplanes.insert(self.insertion_index, split_plane.clone());

        // for contact_points we add all intersections,
        // but it is possible that the three hyperplanes intersect in a line so we need to check one edge for linear dependence first
        // TODO: use a different edge in front and back; from a plane that is part of the front/back shape (maybe needd to do this after pruning hyperplanes???)
        // TODO: rework this to produce less points?
        for (point, plane_ids) in contact_points {
            for (a, b) in [(0, 1), (1, 2), (2, 0)] {
                if !Plane3D::linear_dependent([&split_plane, &hyperplanes[&plane_ids[a]], &hyperplanes[&plane_ids[b]]])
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
            let point = Plane3D::intersect([&hyperplanes[&s1_id], &hyperplanes[&s2_id], &split_plane]);
            front_points.push((point.clone(), [s1_id, s2_id, self.insertion_index]));
            back_points.push((point, [s1_id, s2_id, self.insertion_index]));
        }

        // construct new shapes; todo: reuse self more efficiently
        let mut front = Self::new(self.insertion_index + 1, hyperplanes.clone(), front_points);
        let mut back = Self::new(self.insertion_index + 1, hyperplanes, back_points);

        // hyperplanes that dont show up as part of any intersection point can be pruned;
        front.prune_hyperplanes();
        back.prune_hyperplanes();

        SplitResult::Split(front, back)
    }
}

impl<F> ConvexShape3D<F>
where
    F: Clone + NumRef + NumAssignRef + Signed + Zero + One + PartialOrd + Ord + Eq + Debug,
{
    pub fn bounding_box(r: F) -> ConvexShape3D<F> {
        let x = vec3(F::one(), F::zero(), F::zero());
        let y = vec3(F::zero(), F::one(), F::zero());
        let z = vec3(F::zero(), F::zero(), F::one());

        let bottom = Plane3D::<F>::from_n_and_r0(-z.clone(), -z.clone() * r.clone()); // bottom at -r
        let top = Plane3D::<F>::from_n_and_r0(z.clone(), z * r.clone());
        let left = Plane3D::<F>::from_n_and_r0(-x.clone(), -x.clone() * r.clone());
        let right = Plane3D::<F>::from_n_and_r0(x.clone(), x * r.clone());
        let back = Plane3D::<F>::from_n_and_r0(-y.clone(), -y.clone() * r.clone());
        let front = Plane3D::<F>::from_n_and_r0(y.clone(), y * r.clone());

        let hyperplanes: HashMap<_, _> = vec![bottom, top, left, right, back, front]
            .into_iter()
            .enumerate()
            .collect();

        let point_entry = |i1: HyperplaneIndex, i2: HyperplaneIndex, i3: HyperplaneIndex| -> PointEntry<F, 3> {
            (
                Plane3D::intersect([&hyperplanes[&i1], &hyperplanes[&i2], &hyperplanes[&i3]]),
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

        ConvexShape3D {
            insertion_index: hyperplanes.len(),
            hyperplanes,
            points,
        }
    }
}
