use std::collections::{HashMap, HashSet};

use crate::commutative_tuple::CommutativeTuple;
use crate::hom_point::HomPoint;
use crate::plane::Plane;

type PlaneIndex = usize;
type PointEntry = (HomPoint, (PlaneIndex, PlaneIndex, PlaneIndex));

#[derive(Clone, Debug, Default)]
pub struct ConvexShape {
    insertion_index: PlaneIndex,
    planes: HashMap<PlaneIndex, Plane>,
    points: Vec<PointEntry>, // point and intersection plane indices
}

impl ConvexShape {
    pub fn new_bounding_box(d: i64, z_offset: i64) -> ConvexShape {
        let bottom = Plane::new(0, 0, -1, -z_offset); // - because offset is inverted due to bottom normal pointing down
        let top = Plane::new(0, 0, 1, d + z_offset); // + because z is not inverted because n is pointing in positive direction
        let left = Plane::new(-1, 0, 0, d / 2);
        let right = Plane::new(1, 0, 0, d / 2);
        let back = Plane::new(0, -1, 0, d / 2);
        let front = Plane::new(0, 1, 0, d / 2);

        let planes: HashMap<_, _> = vec![bottom, top, left, right, back, front]
            .into_iter()
            .enumerate()
            .collect();

        let point_entry = |i1: PlaneIndex, i2: PlaneIndex, i3: PlaneIndex| -> PointEntry {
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

    fn from(insertion_index: PlaneIndex, planes: HashMap<PlaneIndex, Plane>, points: Vec<PointEntry>) -> ConvexShape {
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

    /// splits self by split_plane into (Option<front>, Option<back>)
    /// NOTE: this needs the shape to be closed to work correctly, therefore a non-closed ConvexShape should ever be exposed by the api
    pub fn split(mut self, split_plane: Plane) -> (Option<ConvexShape>, Option<ConvexShape>) {
        let mut front_points = Vec::new();
        let mut back_points = Vec::new();
        let mut contact_points = Vec::new(); // points exactly on split plane

        let mut front_edges = HashSet::new();
        let mut back_edges = HashSet::new();

        for &(point, plane_indices) in self.points.iter() {
            let classify = point.classify(split_plane);
            if classify > 0 {
                // point in positive half space
                front_edges.insert(CommutativeTuple(plane_indices.0, plane_indices.1));
                front_edges.insert(CommutativeTuple(plane_indices.1, plane_indices.2));
                front_edges.insert(CommutativeTuple(plane_indices.2, plane_indices.0));
                front_points.push((point, plane_indices));
            } else if classify < 0 {
                // point in negative half space
                back_edges.insert(CommutativeTuple(plane_indices.0, plane_indices.1));
                back_edges.insert(CommutativeTuple(plane_indices.1, plane_indices.2));
                back_edges.insert(CommutativeTuple(plane_indices.2, plane_indices.0));
                back_points.push((point, plane_indices));
            } else {
                // point is element of split_plane
                // dont add these to front or back points yet so we can check if all other points lie on the same side
                contact_points.push((point, plane_indices));
            }
        }

        dbg!(&front_points);
        dbg!(&back_points);
        dbg!(&contact_points);
        //panic!();
        if back_points.is_empty() {
            // no intersection with split_plane; all points lie in the positive half space
            return (Some(self), None);
        } else if front_points.is_empty() {
            // no intersection with split_plane; all points lie in the negative half space
            return (None, Some(self));
        }

        // add contact points to both front and back points
        front_points.extend(&contact_points);
        back_points.extend(contact_points);

        // add a new plane to the shape
        self.planes.insert(self.insertion_index, split_plane);

        // add new intersection points from intersected edges
        for &CommutativeTuple(s1_id, s2_id) in front_edges.intersection(&back_edges) {
            let point = Plane::intersect(self.planes[&s1_id], self.planes[&s2_id], split_plane);
            front_points.push((point, (s1_id, s2_id, self.insertion_index)));
            back_points.push((point, (s1_id, s2_id, self.insertion_index)));
        }

        // construct new shapes; todo: reuse self more efficiently
        let mut front = ConvexShape::from(self.insertion_index + 1, self.planes.clone(), front_points);
        let mut back = ConvexShape::from(self.insertion_index + 1, self.planes, back_points);

        // planes that dont show up as part of any intersection point can be pruned;
        front.prune_planes();
        back.prune_planes();

        (Some(front), Some(back))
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
