use crate::commutative_tuple::CommutativeTuple;
use crate::hom_point::HomPoint;
use crate::plane::Plane;
use num_traits::{PrimInt, Signed};
use std::collections::{HashMap, HashSet};

type PlaneIndex = usize;
type PointEntry<F> = (HomPoint<F>, (PlaneIndex, PlaneIndex, PlaneIndex));

#[derive(Clone, Debug, Default)]
pub struct ConvexShape<F>
where
    F: PrimInt + Signed,
{
    insertion_index: PlaneIndex,
    planes: HashMap<PlaneIndex, Plane<F>>,
    points: Vec<PointEntry<F>>, // point and intersection plane indices
}

#[derive(Clone, Debug)]
pub enum SplitResult<F>
where
    F: PrimInt + Signed,
{
    Front(ConvexShape<F>),
    Back(ConvexShape<F>),
    Split(ConvexShape<F>, ConvexShape<F>),
}

impl<F> SplitResult<F>
where
    F: PrimInt + Signed,
{
    pub fn unwrap_front(self) -> ConvexShape<F> {
        match self {
            SplitResult::Front(sr) => sr,
            SplitResult::Back(_) => panic![],
            SplitResult::Split(front, _) => front,
        }
    }

    pub fn unwrap_back(self) -> ConvexShape<F> {
        match self {
            SplitResult::Front(_) => panic![],
            SplitResult::Back(sr) => sr,
            SplitResult::Split(_, back) => back,
        }
    }
}

impl<F> ConvexShape<F>
where
    F: PrimInt + Signed + core::fmt::Debug,
{
    pub fn new(r: F, z_offset: F) -> ConvexShape<F> {
        let o = F::zero();
        let i = F::one();

        let bottom = Plane::<F>::new_n_r0((o, o, -i), (o, o, z_offset)); // bottom at z = z_offset,
        let top = Plane::<F>::new_n_r0((o, o, i), (o, o, (r + r) + z_offset));
        let left = Plane::<F>::new_n_r0((-i, o, o), (-r, o, o));
        let right = Plane::<F>::new_n_r0((i, o, o), (r, o, o));
        let back = Plane::<F>::new_n_r0((o, -i, o), (o, -r, o));
        let front = Plane::<F>::new_n_r0((o, i, o), (o, r, o));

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

    fn from(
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

    pub fn points(&self) -> &Vec<PointEntry<F>> {
        &self.points
    }

    pub fn plane(&self, index: PlaneIndex) -> &Plane<F> {
        &self.planes[&index]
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
                front_edges.insert(CommutativeTuple(plane_indices.0, plane_indices.1));
                front_edges.insert(CommutativeTuple(plane_indices.1, plane_indices.2));
                front_edges.insert(CommutativeTuple(plane_indices.2, plane_indices.0));
                front_points.push((point, plane_indices));
            } else if classify < F::zero() {
                // point in negative half space
                back_edges.insert(CommutativeTuple(plane_indices.0, plane_indices.1));
                back_edges.insert(CommutativeTuple(plane_indices.1, plane_indices.2));
                back_edges.insert(CommutativeTuple(plane_indices.2, plane_indices.0));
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

        // for contact_points we can use any one edge, and add the already calculated point,
        // but it is possible that the three planes intersect in a line so we need to check one edge for linear dependence first
        // TODO: use a different edge in front and back; from a plane that is part of the front/back shape (maybe needd to do this after pruning planes???)
        for (point, plane_indices) in contact_points {
            if !Plane::linear_dependent(split_plane, planes[&plane_indices.0], planes[&plane_indices.1]) {
                front_points.push((point, (plane_indices.0, plane_indices.1, self.insertion_index)));
                back_points.push((point, (plane_indices.0, plane_indices.1, self.insertion_index)));
            }
            if !Plane::linear_dependent(split_plane, planes[&plane_indices.1], planes[&plane_indices.2]) {
                front_points.push((point, (plane_indices.1, plane_indices.2, self.insertion_index)));
                back_points.push((point, (plane_indices.1, plane_indices.2, self.insertion_index)));
            }
            //if !Plane::linear_dependent(split_plane, planes[&plane_indices.2], planes[&plane_indices.0]) {
            //    front_points.push((point, (plane_indices.2, plane_indices.0, self.insertion_index)));
            //    back_points.push((point, (plane_indices.2, plane_indices.0, self.insertion_index)));
            //}
            // points are inserted twice ince they have 4 planes bordering them
            // TODO: handle a duplicated point being cut exactly again???
            front_points.push((point, plane_indices));
            back_points.push((point, plane_indices));
        }

        // add new intersection points from intersected edges
        for &CommutativeTuple(s1_id, s2_id) in front_edges.intersection(&back_edges) {
            let point = Plane::intersect(planes[&s1_id], planes[&s2_id], split_plane);
            front_points.push((point, (s1_id, s2_id, self.insertion_index)));
            back_points.push((point, (s1_id, s2_id, self.insertion_index)));
        }

        // construct new shapes; todo: reuse self more efficiently
        let mut front = ConvexShape::from(self.insertion_index + 1, planes.clone(), front_points);
        let mut back = ConvexShape::from(self.insertion_index + 1, planes, back_points);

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
        self.planes.retain(|k, _| keep_indices.contains(k));
    }
}
