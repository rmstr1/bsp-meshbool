use crate::convex_shape::ConvexShape;
use crate::point::Point;
use num_traits::{AsPrimitive, PrimInt, Signed};
use std::collections::{BTreeMap, BTreeSet};

#[derive(Clone, Debug)]
pub struct AdjacencyPointMap<F>
where
    F: PrimInt + Signed,
{
    neighbors: BTreeMap<Point<F>, BTreeSet<Point<F>>>,
}

impl<F> AdjacencyPointMap<F>
where
    F: PrimInt + Signed + std::hash::Hash + AsPrimitive<f64> + core::fmt::Debug,
{
    pub fn new() -> AdjacencyPointMap<F> {
        AdjacencyPointMap {
            neighbors: BTreeMap::new(),
        }
    }

    pub fn with_points(points: &[Point<F>]) -> AdjacencyPointMap<F> {
        AdjacencyPointMap {
            neighbors: points.iter().map(|point| (*point, BTreeSet::new())).collect(),
        }
    }

    pub fn from_shape(shape: &ConvexShape<F>) -> AdjacencyPointMap<F> {
        let mut adjacency = AdjacencyPointMap::with_points(&shape.points());
        adjacency.add_edges(&shape.edges());
        adjacency
    }

    pub fn from_shapes(shapes: &[ConvexShape<F>]) -> AdjacencyPointMap<F> {
        let mut adjacency =
            AdjacencyPointMap::with_points(&shapes.iter().flat_map(|shape| shape.points()).collect::<Vec<_>>());
        adjacency.add_edges(&shapes.iter().flat_map(|shape| shape.edges()).collect::<Vec<_>>());
        adjacency
    }

    pub fn add_points(&mut self, points: &[Point<F>]) {
        self.neighbors
            .extend(points.iter().map(|point| (*point, BTreeSet::new())));
    }

    pub fn add_edge(&mut self, a: Point<F>, b: Point<F>) {
        self.neighbors.get_mut(&a).map(|neighbours| neighbours.insert(b));
        self.neighbors.get_mut(&b).map(|neighbours| neighbours.insert(a));
    }

    pub fn add_edges(&mut self, edges: &[(Point<F>, Point<F>)]) {
        for edge in edges {
            self.add_edge(edge.0, edge.1);
        }
    }

    pub fn remove_edge(&mut self, a: Point<F>, b: Point<F>) {
        self.neighbors.get_mut(&a).map(|neighbours| neighbours.remove(&b));
        self.neighbors.get_mut(&b).map(|neighbours| neighbours.remove(&a));
    }

    pub fn neighbors(&self, point: Point<F>) -> &BTreeSet<Point<F>> {
        &self.neighbors[&point]
    }
}

/*#[derive(Clone, Debug)]
pub struct AdjacencyList {
    neighbors: Vec<Vec<usize>>,
}

impl AdjacencyList {
    pub fn new() -> AdjacencyList {
        AdjacencyList { neighbors: Vec::new() }
    }

    pub fn with_n_vertices(n: usize) -> AdjacencyList {
        AdjacencyList {
            neighbors: vec![Vec::new(); n],
        }
    }

    pub fn append_n_vertices(&mut self, a: &[Vec<usize>]) {
        self.neighbors.extend_from_slice(a);
    }

    pub fn add_edge(&mut self, a: usize, b: usize) {
        if !self.neighbors[a].contains(&b) {
            self.neighbors[a].push(b);
        }
        if !self.neighbors[b].contains(&a) {
            self.neighbors[b].push(a);
        }
    }

    pub fn neighbors(&self, index: usize) -> &Vec<usize> {
        &self.neighbors[index]
    }
}*/
