use std::collections::{HashMap, HashSet};

use crate::commutative_tuple::CommutativeTuple;
use crate::hom_point::HomPoint;
use crate::plane::Plane;

type PointIndex = usize;

/// planes and current points
#[derive(Clone, Debug, Default)]
pub struct ConvexShape {
    pub insertion_index: usize,
    pub planes: HashMap<usize, Plane>,
    pub points: Vec<(HomPoint, (usize, usize, usize))>, // point and intersection plane indices
}

pub enum SplitResult {
    Front(ConvexShape),
    Back(ConvexShape),
    Split((ConvexShape, ConvexShape)),
}

impl ConvexShape {
    pub fn new_bounding_box(width: i64, height: i64, z_offset: i64) -> ConvexShape {
        // TODO: insert a new boundnig box
        // cant use split before the c shape is closed
        ConvexShape {
            insertion_index: 0,
            planes: HashMap::new(),
            points: Vec::new(),
        }
    }

    fn from(
        insertion_index: usize,
        planes: HashMap<usize, Plane>,
        points: Vec<(HomPoint, (usize, usize, usize))>,
    ) -> ConvexShape {
        ConvexShape {
            insertion_index,
            planes,
            points,
        }
    }

    /// splits self by split_plane into (front, Option<back>)
    /// if only front is returned no splitting happened.
    /// NOTE: this needs the shape to be closed to work correctly, therefore a non-closed ConvexShape should ever be exposed by the api
    pub fn split(mut self, split_plane: Plane) -> SplitResult {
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
                front_edges.insert(CommutativeTuple(plane_indices.0, plane_indices.2));
                front_points.push((point, plane_indices));
            } else if classify < 0 {
                // point in negative half space
                back_edges.insert(CommutativeTuple(plane_indices.0, plane_indices.1));
                back_edges.insert(CommutativeTuple(plane_indices.1, plane_indices.2));
                back_edges.insert(CommutativeTuple(plane_indices.0, plane_indices.2));
                back_points.push((point, plane_indices));
            } else {
                // point is element of split_plane
                // dont add these to front or back points yet so we can easily check if all points lie on one side or not
                contact_points.push((point, plane_indices));
            }
        }

        if back_points.is_empty() {
            // no intersection with split_plane; all points lie in positive half space
            return SplitResult::Front(self);
        } else if front_points.is_empty() {
            // no intersection with split_plane; all points lie in negative half space
            return SplitResult::Back(self);
        }

        // add contact points to both front and back points
        front_points.extend(&contact_points);
        back_points.extend(contact_points);

        // add a new plane to the shape
        let split_plane_id = self.insertion_index;
        self.planes.insert(self.insertion_index, split_plane);

        // add new intersection points from intersected edges
        for &CommutativeTuple(s1_id, s2_id) in front_edges.intersection(&back_edges) {
            let point = Plane::intersect(self.planes[&s1_id], self.planes[&s2_id], split_plane);
            front_points.push((point, (s1_id, s2_id, split_plane_id)));
            back_points.push((point, (s1_id, s2_id, split_plane_id)));
        }

        // construct new shapes; todo: reuse self more efficiently
        let mut front = ConvexShape::from(self.insertion_index + 1, self.planes.clone(), front_points);
        let mut back = ConvexShape::from(self.insertion_index + 1, self.planes, back_points);

        // planes that dont show up as part of any intersection point can be pruned;
        front.prune_planes();
        back.prune_planes();

        SplitResult::Split((front, back))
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
