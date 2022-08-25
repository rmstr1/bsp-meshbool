use std::collections::HashSet;

use crate::commutative_tuple::CommutativeTuple;
use crate::hom_point::HomPoint;
use crate::plane::Plane;

type PointIndex = usize;

/// planes and current points
#[derive(Clone, Debug, Default)]
pub struct ConvexShape {
    pub planes: Vec<Plane>,
    pub points: Vec<(HomPoint, (usize, usize, usize))>, // point and intersection plane indices
}

impl ConvexShape {
    pub fn new() -> ConvexShape {
        ConvexShape {
            planes: Vec::new(),
            points: Vec::new(),
        }
    }

    fn from(planes: Vec<Plane>, points: Vec<(HomPoint, (usize, usize, usize))>) -> ConvexShape {
        ConvexShape { planes, points }
    }

    /// splits self by split_plane into (front, back)
    pub fn split(mut self, split_plane: Plane) -> (ConvexShape, ConvexShape) {
        let mut front_points = Vec::new();
        let mut back_points = Vec::new();

        let mut front_edges = HashSet::new();
        let mut back_edges = HashSet::new();

        for (point, plane_indices) in self.points.into_iter() {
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
                // TODO?
                front_points.push((point, plane_indices));
                back_points.push((point, plane_indices));
            }
        }

        let split_plane_id = self.planes.len();
        for CommutativeTuple(plane_1_id, plane_2_id) in front_edges.intersection(&back_edges) {
            let point = Plane::intersect(
                self.planes[*plane_1_id],
                self.planes[*plane_2_id],
                split_plane,
            );
            front_points.push((point, (*plane_1_id, *plane_2_id, split_plane_id)));
            back_points.push((point, (*plane_1_id, *plane_2_id, split_plane_id)));
        }

        self.planes.push(split_plane);

        let front = ConvexShape::from(self.planes.clone(), front_points);
        let back = ConvexShape::from(self.planes, back_points);
        (front, back)
    }
}
