use crate::convex_shape_nd::{ConvexShapeN, PointEntry, SplitResult, Splittable};
use crate::primitives_2d::{Line2D, Point2D};
use crate::primitives_nd::Intersect;
use crate::primitives_nd::{DualPoint, PointN};
use gmath::vec2::vec2;
use num_traits::{NumAssignRef, NumRef, One, Signed, Zero};
use std::collections::{HashMap, HashSet};
use std::fmt::Debug;

pub type LineIndex = usize;
pub type ConvexPolygon<F> = ConvexShapeN<F, 2>;

impl<F> Splittable<F, 2> for ConvexPolygon<F>
where
    F: Clone + NumRef + NumAssignRef + Signed + Zero + One + PartialOrd + Ord + Eq + Debug,
{
    fn split(&self, split_line: DualPoint<F, 2>, ignore_zero_area_split: bool) -> SplitResult<F, 2> {
        let mut front_points = Vec::new();
        let mut back_points = Vec::new();
        let mut contact_points = Vec::new(); // points exactly on split line

        let mut front_edges = HashSet::new();
        let mut back_edges = HashSet::new();

        for (point, line_ids) in self.points.iter() {
            let classify = point.classify(&split_line);
            if classify > F::zero() {
                // point in positive half space
                front_edges.insert(line_ids[0]);
                front_edges.insert(line_ids[1]);
                front_points.push((point.clone(), *line_ids));
            } else if classify < F::zero() {
                // point in negative half space
                back_edges.insert(line_ids[0]);
                back_edges.insert(line_ids[1]);
                back_points.push((point.clone(), *line_ids));
            } else {
                // point is element of split_line
                contact_points.push((point.clone(), *line_ids));
            }
        }

        if contact_points.is_empty() || ignore_zero_area_split {
            if front_points.is_empty() {
                // no intersection with split_line; all points lie in the positive half space
                return SplitResult::Back(self.clone());
            } else if back_points.is_empty() {
                // no intersection with split_line; all points lie in the negative half space
                return SplitResult::Front(self.clone());
            }
        }

        // add a new line to the shape
        let mut dual_points = self.dual_points.clone();
        dual_points.insert(self.insertion_index, split_line.clone());

        // for contact_points we add all intersections,
        // but it is possible that the three dual_points intersect in a line so we need to check one edge for linear dependence first
        // TODO: use a different edge in front and back; from a line that is part of the front/back shape (maybe needd to do this after pruning dual_points???)
        // TODO: rework this to produce less points?
        for (point, line_ids) in contact_points {
            for line_id in line_ids {
                if !DualPoint::<F, 2>::linear_dependent(&split_line, &dual_points[&line_id]) {
                    if !front_points.is_empty() {
                        front_points.push((point.clone(), [line_id, self.insertion_index]));
                    }
                    back_points.push((point.clone(), [line_id, self.insertion_index]));
                }
            }
            if !front_points.is_empty() {
                front_points.push((point.clone(), line_ids));
            }
            back_points.push((point, line_ids));
        }

        // Add new intersection points to front and back shapes
        for s_id in front_edges.intersection(&back_edges) {
            let point = DualPoint::<F, 2>::intersect([&dual_points[s_id], &split_line]);
            front_points.push((point.clone(), [*s_id, self.insertion_index]));
            back_points.push((point, [*s_id, self.insertion_index]));
        }

        // construct new shapes; todo: reuse self more efficiently
        let mut front = ConvexPolygon::new(self.insertion_index + 1, dual_points.clone(), front_points);
        let mut back = ConvexPolygon::new(self.insertion_index + 1, dual_points, back_points);

        // dual_points that dont show up as part of any intersection point can be pruned;
        front.prune_dual_points();
        back.prune_dual_points();

        SplitResult::Split(front, back)
    }
}

impl<F> ConvexPolygon<F>
where
    F: Clone + NumRef + NumAssignRef + Signed + Zero + One + PartialOrd + Ord + Eq + Debug,
{
    pub fn bounding_box(r: F) -> ConvexPolygon<F> {
        let x = vec2(F::one(), F::zero()) * r.clone();
        let y = vec2(F::zero(), F::one()) * r;

        let bl = -x.clone() - y.clone();
        let br = x.clone() - y.clone();
        let tr = x.clone() + y.clone();
        let tl = -x.clone() + y.clone();

        let bottom = Line2D::<F>::from_p_q(bl.clone(), br.clone()); // bottom at -r
        let top = Line2D::<F>::from_p_q(tr.clone(), tl.clone());
        let left = Line2D::<F>::from_p_q(tl, bl);
        let right = Line2D::<F>::from_p_q(br, tr);

        let dual_points: HashMap<_, _> = vec![bottom, top, left, right].into_iter().enumerate().collect();

        let point_entry = |i1: LineIndex, i2: LineIndex| -> PointEntry<F, 2> {
            (Line2D::intersect([&dual_points[&i1], &dual_points[&i2]]), [i1, i2])
        };

        let mut points = Vec::new();
        points.push(point_entry(0, 3));
        points.push(point_entry(3, 1));
        points.push(point_entry(1, 2));
        points.push(point_entry(2, 0));

        ConvexPolygon {
            insertion_index: dual_points.len(),
            dual_points,
            points,
        }
    }

    pub fn get_edge_from_line_index(&self, line_index: LineIndex) -> Option<ConvexPolygon<F>> {
        if self.dual_points.get(&line_index).is_none() {
            return None;
        }
        let points: Vec<_> = self
            .points
            .iter()
            .filter(|(_, [s1_id, s2_id])| *s1_id == line_index || *s2_id == line_index)
            .cloned()
            .collect();
        let mut polygon = ConvexPolygon::new(self.insertion_index, self.dual_points.clone(), points);
        polygon.prune_dual_points();
        Some(polygon)
    }
}
