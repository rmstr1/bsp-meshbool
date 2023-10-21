use crate::primitives_2d::{Line2D, Point2D};
use crate::primitives_nd::Intersect;
use gmath::vec2::vec2;
use num_traits::{NumAssignRef, NumRef, One, Signed, Zero};
use std::collections::{HashMap, HashSet};
use std::fmt::Debug;

pub type LineIndex = usize;
type Point2DEntry<F> = (Point2D<F>, [LineIndex; 2]);

#[derive(Clone, Debug, Default)]
pub struct ConvexPolygon<F> {
    insertion_index: LineIndex,
    lines: HashMap<LineIndex, Line2D<F>>,
    points: Vec<Point2DEntry<F>>, // point and intersection line indices
}

#[derive(Clone, Debug)]
pub enum SplitResult<F> {
    Front(ConvexPolygon<F>),
    Back(ConvexPolygon<F>),
    Split(ConvexPolygon<F>, ConvexPolygon<F>),
}

impl<F> SplitResult<F>
where
    F: Clone + Signed,
{
    pub fn back(self) -> Option<ConvexPolygon<F>> {
        match self {
            SplitResult::Front(_front) => None,
            SplitResult::Back(back) => Some(back),
            SplitResult::Split(_front, back) => Some(back),
        }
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

        let lines: HashMap<_, _> = vec![bottom, top, left, right].into_iter().enumerate().collect();

        let point_entry = |i1: LineIndex, i2: LineIndex| -> Point2DEntry<F> {
            (Line2D::intersect([&lines[&i1], &lines[&i2]]), [i1, i2])
        };

        let mut points = Vec::new();
        points.push(point_entry(0, 3));
        points.push(point_entry(3, 1));
        points.push(point_entry(1, 2));
        points.push(point_entry(2, 0));

        ConvexPolygon {
            insertion_index: lines.len(),
            lines,
            points,
        }
    }

    fn new(
        insertion_index: LineIndex,
        lines: HashMap<LineIndex, Line2D<F>>,
        points: Vec<Point2DEntry<F>>,
    ) -> ConvexPolygon<F> {
        ConvexPolygon {
            insertion_index,
            lines,
            points,
        }
    }

    pub fn n_lines(&self) -> usize {
        self.lines.len()
    }

    pub fn n_points(&self) -> usize {
        self.points.len()
    }

    pub fn point_entries(&self) -> &Vec<Point2DEntry<F>> {
        &self.points
    }

    pub fn points(&self) -> impl Iterator<Item = Point2D<F>> + '_ {
        self.points.iter().map(|(point, _)| point.clone())
    }

    pub fn line(&self, index: LineIndex) -> &Line2D<F> {
        &self.lines[&index]
    }

    pub fn lines(&self) -> impl Iterator<Item = (&LineIndex, &Line2D<F>)> + '_ {
        self.lines.iter()
    }

    pub fn line_ids(&self) -> impl Iterator<Item = &LineIndex> + '_ {
        self.lines.keys()
    }

    pub fn line_values(&self) -> impl Iterator<Item = &Line2D<F>> + '_ {
        self.lines.values()
    }

    pub fn contains_line_id(&self, index: LineIndex) -> bool {
        self.lines.contains_key(&index)
    }

    pub fn last_cutting_line_index(&self) -> LineIndex {
        self.insertion_index
    }

    /// splits self by split_line into SplitResult
    /// NOTE: this needs the shape to be closed to work correctly, therefore a non-closed ConvexPolygon should never be exposed by the api
    pub fn split(&self, split_line: Line2D<F>, ignore_zero_area_split: bool) -> SplitResult<F> {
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
        let mut lines = self.lines.clone();
        lines.insert(self.insertion_index, split_line.clone());

        // for contact_points we add all intersections,
        // but it is possible that the three lines intersect in a line so we need to check one edge for linear dependence first
        // TODO: use a different edge in front and back; from a line that is part of the front/back shape (maybe needd to do this after pruning lines???)
        // TODO: rework this to produce less points?
        for (point, line_ids) in contact_points {
            for line_id in line_ids {
                if !Line2D::linear_dependent(&split_line, &lines[&line_id]) {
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
            let point = Line2D::intersect([&lines[s_id], &split_line]);
            front_points.push((point.clone(), [*s_id, self.insertion_index]));
            back_points.push((point, [*s_id, self.insertion_index]));
        }

        // construct new shapes; todo: reuse self more efficiently
        let mut front = ConvexPolygon::new(self.insertion_index + 1, lines.clone(), front_points);
        let mut back = ConvexPolygon::new(self.insertion_index + 1, lines, back_points);

        // lines that dont show up as part of any intersection point can be pruned;
        front.prune_lines();
        back.prune_lines();

        SplitResult::Split(front, back)
    }

    /// prune lines that are not part of any intersection point
    pub fn prune_lines(&mut self) {
        let keep_indices: HashSet<_> = self.points.iter().flat_map(|(_, line_ids)| line_ids).collect();
        self.lines.retain(|line_id, _| keep_indices.contains(line_id));
    }

    pub fn iter_edges(&self) -> impl Iterator<Item = (LineIndex, ConvexPolygon<F>)> + '_ {
        let mut faces = HashMap::new();
        for (point, line_ids) in self.point_entries().iter() {
            for line_id in line_ids {
                faces
                    .entry(*line_id)
                    .and_modify(|points: &mut Vec<_>| points.push((point.clone(), *line_ids)))
                    .or_insert(vec![(point.clone(), *line_ids)]);
            }
        }
        faces.into_iter().map(|(line_id, points)| {
            let mut shape = ConvexPolygon::new(self.insertion_index, self.lines.clone(), points);
            shape.prune_lines();
            (line_id, shape)
        })
    }

    pub fn get_edge_from_line_index(&self, line_index: LineIndex) -> Option<ConvexPolygon<F>> {
        if self.lines.get(&line_index).is_none() {
            return None;
        }
        let points: Vec<_> = self
            .points
            .iter()
            .filter(|(_, [s1_id, s2_id])| *s1_id == line_index || *s2_id == line_index)
            .cloned()
            .collect();
        let mut polygon = ConvexPolygon::new(self.insertion_index, self.lines.clone(), points);
        polygon.prune_lines();
        Some(polygon)
    }

    /// Checks if the line normal is counterclockwise by checking if the first point that is not on the line is in front(right) or in the back(öeft);
    /// defauts to true
    /// Only gives the correct answer for for concave shapes with non-zero volume, and if the line does not pass through the shape.
    pub(crate) fn edge_line_is_counterclockwise(&self, line: &Line2D<F>) -> bool {
        self.points
            .iter()
            .find_map(|(point, _)| {
                let classify = point.classify(line);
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
