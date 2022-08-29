use crate::convex_shape::{ConvexShape, SplitResult};
use crate::indexed_tree_traversal::Tree;
use crate::plane::Plane;
use num_traits::{PrimInt, Signed};

type BspIndex = usize;

#[derive(Copy, Clone, Debug)]
pub enum Node<F>
where
    F: PrimInt + Signed,
{
    Internal(Internal<F>),
    Leaf(bool),
}

#[derive(Copy, Clone, Debug)]
pub struct Internal<F>
where
    F: PrimInt + Signed,
{
    plane: Plane<F>,
    front: BspIndex,
    back: BspIndex,
}

#[derive(Clone, Debug)]
pub struct BspTree<F>
where
    F: PrimInt + Signed,
{
    nodes: Vec<Node<F>>,
    bounding_box: ConvexShape<F>,
}

impl<F> Tree<BspIndex> for BspTree<F>
where
    F: PrimInt + Signed,
{
    fn children(&self, index: &BspIndex) -> Vec<BspIndex> {
        match self.nodes[*index] {
            Node::Internal(internal) => vec![internal.front, internal.back],
            Node::Leaf(_) => vec![],
        }
    }
}

impl<F> Tree<(BspIndex, ConvexShape<F>)> for BspTree<F>
where
    F: PrimInt + Signed,
{
    fn children(&self, node: &(BspIndex, ConvexShape<F>)) -> Vec<(BspIndex, ConvexShape<F>)> {
        match self.nodes[node.0] {
            Node::Internal(internal) => match node.1.split(internal.plane) {
                SplitResult::Front(sr) => self.children(&(internal.front, sr)), // recursively skip skip non-cutting nodes
                SplitResult::Back(sr) => self.children(&(internal.back, sr)), // recursively skip skip non-cutting nodes
                SplitResult::Split(front, back) => vec![(internal.front, front), (internal.back, back)],
            },
            Node::Leaf(_) => vec![],
        }
    }
}

impl<F> BspTree<F>
where
    F: PrimInt + Signed,
{
    pub fn new(bb_diameter: F) -> BspTree<F> {
        BspTree {
            bounding_box: ConvexShape::new(bb_diameter, -bb_diameter / (F::one() + F::one())),
            nodes: vec![Node::Leaf(true)],
        }
    }

    pub fn size(&self) -> usize {
        self.nodes.len()
    }

    pub fn iter_inner_leafs_with_shapes(&self) -> impl Iterator<Item = (BspIndex, ConvexShape<F>)> + '_ {
        let start_node = (0, self.bounding_box.clone());
        self.iter_breadth_first(start_node).filter(|(index, _shape)| {
            if let Node::Leaf(is_inside) = self.nodes[*index] {
                is_inside
            } else {
                false
            }
        })
    }

    pub fn get_inner_leaf_node_indices(&mut self) -> Vec<BspIndex> {
        self.nodes
            .iter()
            .enumerate()
            .filter_map(|(index, node)| match node {
                Node::Leaf(is_inside) if *is_inside => Some(index),
                _ => None,
            })
            .collect()
    }

    fn increase_root_index(bsp_tree: &mut BspTree<F>, root_index: usize) {
        for node in bsp_tree.nodes.iter_mut() {
            match node {
                Node::Leaf(_) => (),
                Node::Internal(node) => {
                    node.front += root_index;
                    node.back += root_index;
                }
            };
        }
    }

    pub fn intersect(&mut self, other: BspTree<F>) {
        // TODO: only insert is inside region in the first place; OR: prune after intersection or add an interior intersection and prune after full
        // nTODO: https://www.researchgate.net/profile/Ching-Kuang-Shene/publication/222424106_Improved_Binary_Space_Partition_merging/links/59fa7d5b458515d20c7d505a/Improved-Binary-Space-Partition-merging.pdf?origin=publication_detail
        assert![!other.nodes.is_empty()];

        let leaf_shapes: Vec<_> = self.iter_inner_leafs_with_shapes().collect();

        for (index, shape) in leaf_shapes {
            let insert_tree = other.clone();
            let index_offset = self.nodes.len() - 1;
            for (other_node_index, _shape) in insert_tree.iter_breadth_first((0, shape)).enumerate() {
                let new_node = insert_tree.nodes[other_node_index];
                match new_node {
                    Node::Leaf(_) => (),
                    Node::Internal(mut node) => {
                        node.front = index_offset + other_node_index + 1;
                        node.back = index_offset + other_node_index + 2;
                    }
                }
                if other_node_index == 0 {
                    self.nodes[index] = new_node;
                } else {
                    self.nodes.push(new_node);
                }
            }
        }

        //for index in self.get_inner_leaf_node_indices().into_iter() {
        //    let mut insert_tree = other.clone();
        //    increase_root_index(&mut insert_tree, self.nodes.len() - 1);
        //    self.nodes[index] = insert_tree.nodes[0]; // insert the root at current leaf location
        //    self.nodes.extend(insert_tree.nodes.into_iter().skip(1)); // append the remaining nodes at the end
        //}
    }

    /// !(!self & !other)
    pub fn union(&mut self, mut other: BspTree<F>) {
        self.negate();
        other.negate();
        self.intersect(other);
        self.negate();
    }

    /// self & !other
    pub fn subtract(&mut self, mut other: BspTree<F>) {
        other.negate();
        self.intersect(other);
    }

    /// negate is_inside for all leafs
    pub fn negate(&mut self) {
        for node in self.nodes.iter_mut() {
            //(node.b, node.c) = (node.c, node.b);
            //(node.front, node.back) = (node.back, node.front);
            match node {
                Node::Leaf(is_inside) => *is_inside = !*is_inside,
                Node::Internal(_) => (),
            };
        }
    }
}
