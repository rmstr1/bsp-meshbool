use super::bsp_node::{BspNode, Internal, NodeIndex};
use super::convex_shape::{ConvexShape, HyperplaneIndex, SplitResult, Splittable};
use crate::primitives::{Hyperplane, Point};
use crate::trait_aliases::OrderedField;
use crate::tree_traversal::TreeDepthFirstIter;
use gmath::combinatorics::binomial;
use std::collections::{BTreeSet, HashMap};
use std::fmt::Debug;

#[derive(Clone, Debug)]
pub struct BspTree<F, const DIM: usize>
where
    [(); binomial(DIM + 0 + 1, 1)]:,
    [(); binomial(DIM + 0 + 1, DIM)]:,
{
    pub(crate) nodes: Vec<BspNode<F, DIM>>,
    pub(crate) bounding_shape: ConvexShape<F, DIM>,
}

type SiblingMapping = HashMap<HyperplaneIndex, NodeIndex>;

#[derive(Copy, Clone, Debug)]
pub(crate) enum ParentUpdate {
    None,
    Front(NodeIndex),
    Back(NodeIndex),
    Replace(NodeIndex),
}

#[derive(Clone, Debug)]
pub(crate) struct BoundaryPolytope<F, const DIM: usize>
where
    [(); binomial(DIM + 0 + 1, 1)]:,
    [(); binomial(DIM + 0 + 1, DIM)]:,
{
    pub hyperplane: Hyperplane<F, DIM>,
    pub points: BTreeSet<Point<F, DIM>>,
}

impl<F, const DIM: usize> BspTree<F, DIM>
where
    F: OrderedField,
    [(); binomial(DIM + 0 + 1, 1)]:,
    [(); binomial(DIM + 0 + 1, DIM)]:,
    [(); 2_usize.pow((DIM + 0 + 1) as u32)]:,
    [(); DIM + 0 + 1 + 1]:,
    ConvexShape<F, DIM>: Splittable<F, DIM>,
{
    pub(crate) fn with_bounding_shape(bounding_shape: ConvexShape<F, DIM>) -> Self {
        BspTree {
            bounding_shape,
            nodes: vec![BspNode::Leaf(true)],
        }
    }

    pub fn size(&self) -> usize {
        self.nodes.len()
    }

    pub(crate) fn bounding_shape(&self) -> &ConvexShape<F, DIM> {
        &self.bounding_shape
    }

    //pub(crate) fn node(&self, index: NodeIndex) -> Option<&BspNode<F, DIM>> {
    //    self.nodes.get(index)
    //}

    // ===== iterators =====

    /// iter subtree at index
    pub(crate) fn iter_subtree(&self, index: NodeIndex) -> impl Iterator<Item = NodeIndex> {
        TreeDepthFirstIter::new(index, |node: &usize| match &self.nodes[*node] {
            BspNode::Internal(internal) => vec![internal.front, internal.back],
            BspNode::Leaf(_) => vec![],
        })
    }

    /// iter subtree leafs at index
    pub(crate) fn iter_subtree_leafs(&self, index: NodeIndex) -> impl Iterator<Item = NodeIndex> {
        self.iter_subtree(index)
            .filter(|node_id| self.nodes[*node_id].is_leaf())
    }

    /// iter subtree leafs at index
    //pub(crate) fn iter_subtree_inner_leafs(&self, index: NodeIndex) -> impl Iterator<Item = NodeIndex> {
    //    self.iter_subtree(index)
    //        .filter(|node_id| self.nodes[*node_id].is_leaf_inside())
    //}

    /// iter subtree leafs at index
    pub(crate) fn iter_subtree_outer_leafs(&self, index: NodeIndex) -> impl Iterator<Item = NodeIndex> {
        self.iter_subtree(index)
            .filter(|node_id| self.nodes[*node_id].is_leaf_outside())
    }

    /// accumulate shapes and iterate over leaf nodes with shapes
    pub(crate) fn iter_shapes(&self) -> impl Iterator<Item = (NodeIndex, ConvexShape<F, DIM>)> {
        let start_node = (0, self.bounding_shape.clone());
        TreeDepthFirstIter::new(start_node, |node: &(NodeIndex, ConvexShape<F, DIM>)| {
            let (node_id, shape) = node;
            match &self.nodes[*node_id] {
                BspNode::Internal(internal) => match shape.split(internal.splitter.clone()) {
                    SplitResult::Front(front) => vec![(internal.front, front)],
                    SplitResult::Back(back) => vec![(internal.back, back)],
                    SplitResult::Split(front, back) => vec![(internal.front, front), (internal.back, back)],
                },
                BspNode::Leaf(_) => vec![],
            }
        })
    }

    /// accumulate shapes and iterate over leaf nodes with shapes
    pub(crate) fn iter_leafs_with_shapes(&self) -> impl Iterator<Item = (NodeIndex, ConvexShape<F, DIM>)> {
        self.iter_shapes()
            .filter(|(node_id, _shape)| self.nodes[*node_id].is_leaf())
    }

    /// accumulate shapes and iterate over either inner or outer leaf nodes with shapes; where inner/outer is specified by is_inside
    pub(crate) fn iter_leafs_with_shapes_masked(
        &self,
        is_inside: bool,
    ) -> impl Iterator<Item = (NodeIndex, ConvexShape<F, DIM>)> {
        self.iter_shapes()
            .filter(move |(node_id, _shape)| self.nodes[*node_id].is_leaf_masked(is_inside))
    }

    /// iter with sibling_mapping for each shape, which maps the plane id of the shape to ist sibling node in the bsp tree
    /// NOTE: expects non-splitting planes to be pruned before this function is called
    pub(crate) fn iter_shapes_with_sibling_mapping(
        &self,
    ) -> impl Iterator<Item = (NodeIndex, ConvexShape<F, DIM>, SiblingMapping)> {
        let start_node = (0, self.bounding_shape.clone(), HashMap::new());
        TreeDepthFirstIter::new(start_node, |node: &(NodeIndex, ConvexShape<F, DIM>, SiblingMapping)| {
            let (node_id, shape, sibling_mapping) = node;
            match &self.nodes[*node_id] {
                BspNode::Internal(internal) => match shape.split(internal.splitter.clone()) {
                    // SplitResult::Front/Back should generally not be reached because non-splitting planes should have been pruned before calling this function.
                    SplitResult::Front(front) => {
                        vec![(internal.front, front, sibling_mapping.clone())]
                    }
                    SplitResult::Back(back) => {
                        vec![(internal.back, back, sibling_mapping.clone())]
                    }
                    SplitResult::Split(front, back) => {
                        let plane_id = shape.last_cutting_hyperplane_index();
                        let mut front_sibling_mapping = sibling_mapping.clone();
                        front_sibling_mapping.insert(plane_id, internal.back);

                        let mut back_sibling_mapping = sibling_mapping.clone();
                        back_sibling_mapping.insert(plane_id, internal.front);

                        vec![
                            (internal.front, front, front_sibling_mapping),
                            (internal.back, back, back_sibling_mapping),
                        ]
                    }
                },
                BspNode::Leaf(_) => vec![],
            }
        })
    }

    /// for pruning iteration; ParentUpdate is what needs to be done to the parent node to correctly connect the new tree
    fn iter_subtree_shapes_with_parent_update(
        &self,
        start_node: (NodeIndex, ConvexShape<F, DIM>, ParentUpdate),
    ) -> impl Iterator<Item = (NodeIndex, ConvexShape<F, DIM>, ParentUpdate)> {
        TreeDepthFirstIter::new(start_node, |node: &(NodeIndex, ConvexShape<F, DIM>, ParentUpdate)| {
            fn _children<F, const DIM: usize>(
                tree: &BspTree<F, DIM>,
                check_node_id: NodeIndex,
                parent_id: NodeIndex,
                shape: &ConvexShape<F, DIM>,
            ) -> Vec<(NodeIndex, ConvexShape<F, DIM>, ParentUpdate)>
            where
                F: OrderedField,
                [(); binomial(DIM + 0 + 1, 1)]:,
                [(); binomial(DIM + 0 + 1, DIM)]:,
                ConvexShape<F, DIM>: Splittable<F, DIM>,
            {
                match &tree.nodes[check_node_id] {
                    BspNode::Internal(internal) => match shape.split(internal.splitter.clone()) {
                        SplitResult::Front(front) => {
                            if let BspNode::Leaf(_) = tree.nodes[internal.front] {
                                vec![(internal.front, front, ParentUpdate::Replace(parent_id))]
                            } else {
                                _children(tree, internal.front, parent_id, &front)
                            }
                        }
                        SplitResult::Back(back) => {
                            if let BspNode::Leaf(_) = tree.nodes[internal.back] {
                                vec![(internal.back, back, ParentUpdate::Replace(parent_id))]
                            } else {
                                _children(tree, internal.back, parent_id, &back)
                            }
                        }
                        SplitResult::Split(front, back) => {
                            if parent_id == check_node_id {
                                vec![
                                    (internal.front, front, ParentUpdate::Front(parent_id)),
                                    (internal.back, back, ParentUpdate::Back(parent_id)),
                                ]
                            } else {
                                // Some non-splitting nodes were between parent_id and check_node_id; therefore replace parent_id with this node
                                // NOTE: split() is called again on this node in a later iteration!
                                vec![(check_node_id, shape.clone(), ParentUpdate::Replace(parent_id))]
                            }
                        }
                    },
                    BspNode::Leaf(_) => vec![],
                }
            }
            let (node_id, shape, _parent_update) = node;
            _children(self, *node_id, *node_id, shape)
        })
    }

    // ===== boolean helper methods =====

    /// recursively merge nodes that contain same location leaf nodes ((in, in) or (out, out))
    pub(crate) fn merge_suboptimal_leafs(&mut self) {
        loop {
            let merge_nodes: Vec<_> = self
                .nodes
                .iter()
                .enumerate()
                .filter_map(|(node_id, node)| match node {
                    BspNode::Internal(internal) => match (&self.nodes[internal.front], &self.nodes[internal.back]) {
                        (BspNode::Leaf(true), BspNode::Leaf(true)) => Some((node_id, true)),
                        (BspNode::Leaf(false), BspNode::Leaf(false)) => Some((node_id, false)),
                        _ => None,
                    },
                    BspNode::Leaf(_) => None,
                })
                .collect();

            if merge_nodes.len() == 0 {
                break;
            }

            //TODO: perf: iter only merge_nodes in next iteration
            for (node_id, is_inside) in merge_nodes {
                self.nodes[node_id] = BspNode::Leaf(is_inside)
            }
        }
    }

    /// collapses all nodes with non-cutting planes
    pub(crate) fn collapse_non_cutting_nodes(&mut self) {
        *self = self.intersect_with_convex_shape(&self.bounding_shape);
    }

    /// collapses all non-cutting nodes wrt. the input shape
    fn intersect_with_convex_shape(&self, shape: &ConvexShape<F, DIM>) -> Self {
        let mut pruned_nodes = Vec::new();
        let mut index_mapping = HashMap::new(); // index mapping from old to new index

        let start_node = (0, shape.clone(), ParentUpdate::None);
        let mut new_index = 0;

        // collapse_non_cutting_nodes nodes into pruned_nodes and collect index change into index_mapping
        for (old_index, _shape, update_parent) in self.iter_subtree_shapes_with_parent_update(start_node) {
            match update_parent {
                ParentUpdate::None => {
                    index_mapping.insert(old_index, new_index);
                    pruned_nodes.push(self.nodes[old_index].clone());
                    new_index += 1;
                }
                ParentUpdate::Front(parent_id) => {
                    index_mapping.insert(old_index, new_index);
                    pruned_nodes.push(self.nodes[old_index].clone());
                    pruned_nodes[index_mapping[&parent_id]].unwrap_internal_mut().front = new_index;
                    new_index += 1;
                }
                ParentUpdate::Back(parent_id) => {
                    index_mapping.insert(old_index, new_index);
                    pruned_nodes.push(self.nodes[old_index].clone());
                    pruned_nodes[index_mapping[&parent_id]].unwrap_internal_mut().back = new_index;
                    new_index += 1;
                }
                ParentUpdate::Replace(parent_id) => {
                    pruned_nodes[index_mapping[&parent_id]] = self.nodes[old_index].clone();
                    index_mapping.insert(old_index, index_mapping[&parent_id]); // point from old_index to the replaced index
                }
            }
        }

        let tree = BspTree {
            nodes: pruned_nodes,
            bounding_shape: shape.clone(),
        };

        tree
    }

    fn increase_root_index(&mut self, root_index: usize) {
        for node in self.nodes.iter_mut() {
            match node {
                BspNode::Leaf(_) => (),
                BspNode::Internal(node) => {
                    node.front += root_index;
                    node.back += root_index;
                }
            };
        }
    }

    // ===== boolean ops =====

    fn merge_masked(&mut self, other: Self, is_inside: bool) {
        assert![!other.nodes.is_empty()];
        let inner_leafs: Vec<_> = self.iter_leafs_with_shapes_masked(is_inside).collect(); // TODO: cached
        for (leaf_id, leaf_shape) in inner_leafs {
            let mut pruned_tree = other.intersect_with_convex_shape(&leaf_shape);
            if !pruned_tree.nodes.is_empty() {
                let base_index = self.nodes.len() - 1;
                pruned_tree.increase_root_index(base_index);
                self.nodes[leaf_id] = pruned_tree.nodes[0].clone(); // insert the root at current leaf location
                self.nodes.extend(pruned_tree.nodes.into_iter().skip(1)); // append the remaining nodes at the end
            }
        }
        self.merge_suboptimal_leafs();
        self.collapse_non_cutting_nodes();
    }

    /// computes the intersection of self with other
    /// at each INNER leaf shape of self, add the bsp tree of other, intersected with the leaf shape.
    pub fn intersect(&mut self, other: Self) {
        self.merge_masked(other, true);
    }

    /// computes the union of self with other
    /// at each OUTER leaf shape of self, add the bsp tree of other, intersected with the leaf shape.
    pub fn union(&mut self, other: Self) {
        self.merge_masked(other, false);
    }

    /// negates is_inside for all leafs
    pub fn negate(&mut self) {
        for node in self.nodes.iter_mut() {
            match node {
                BspNode::Leaf(is_inside) => *is_inside = !*is_inside,
                BspNode::Internal(_) => {}
            };
        }
    }

    /// self & !other
    pub fn subtract(&mut self, mut other: Self) {
        other.negate();
        self.intersect(other);
    }

    /// computes the plane cut of self by cut_plane
    pub fn cut(&mut self, cut_plane: Hyperplane<F, DIM>) {
        let mut cut_tree = BspTree::<F, DIM>::with_bounding_shape(self.bounding_shape().clone());
        cut_tree.nodes = vec![
            BspNode::Internal(Internal {
                splitter: cut_plane,
                front: 1,
                back: 2,
            }),
            BspNode::Leaf(false),
            BspNode::Leaf(true),
        ];
        self.intersect(cut_tree);
    }
    // ===== edit ops =====

    fn map(&mut self, map_fn: impl Fn(&mut Hyperplane<F, DIM>)) {
        for node in self.nodes.iter_mut() {
            match node {
                BspNode::Internal(node) => (map_fn)(&mut node.splitter),
                BspNode::Leaf(_) => (),
            }
        }
    }

    pub fn mirror_dim(&mut self, dim: usize) {
        self.map(|hyperplane| hyperplane.mirror_dim(dim));
    }

    pub fn rotate_dim_a_onto_dim_b(&mut self, dim_a: usize, dim_b: usize) {
        self.map(|hyperplane| {
            hyperplane.swap_dims(dim_a, dim_b);
            hyperplane.mirror_dim(dim_a);
        });
    }

    // === transformations ===

    pub fn translate<T>(&mut self, translate_by: [T; DIM])
    where
        [(); binomial(DIM + 0 + 1, DIM + 0 + 1 - 1)]:,
        [(); binomial(DIM + 0 + 1, DIM + 0 + 1 - DIM)]:,
        F: From<T>,
    {
        let translate_by_converted = translate_by.map(|v| F::from(v));
        self.map(|hyperplane| hyperplane.translate(&translate_by_converted));
    }

    pub fn scale<T>(&mut self, scale: T)
    where
        [(); binomial(DIM + 0 + 1, DIM + 0 + 1 - 1)]:,
        [(); binomial(DIM + 0 + 1, DIM + 0 + 1 - DIM)]:,
        F: From<T>,
    {
        let scale_converted = F::from(scale);
        self.map(|hyperplane| hyperplane.scale(&scale_converted));
    }

    // TODO: scale, shear, twist, screw, sweep 3d, extrude, grow, shrink etc
}
