use crate::convex_shape::{ConvexShape, PlaneIndex, SplitResult};
use crate::plane::Plane;
use crate::point::Point;
use crate::tree_traversal::TreeDepthFirstIter;
use num_traits::{AsPrimitive, Euclid, PrimInt, Signed};
use std::collections::{BTreeSet, HashMap, HashSet};
use std::fmt::Debug;
use std::hash::Hash;

pub type NodeIndex = usize;

#[derive(Copy, Clone, Debug)]
pub enum Node<F> {
    Internal(Internal<F>),
    Leaf(bool),
}

#[derive(Copy, Clone, Debug)]
pub struct Internal<F> {
    plane: Plane<F>,
    front: NodeIndex,
    back: NodeIndex,
}

impl<F> Node<F>
where
    F: PrimInt + Signed + AsPrimitive<f64> + Debug + Hash,
{
    fn unwrap_internal_mut(&mut self) -> &mut Internal<F> {
        match self {
            Node::Internal(node) => node,
            _ => panic!(),
        }
    }

    pub fn is_internal(&self) -> bool {
        match self {
            Node::Internal(_) => true,
            _ => false,
        }
    }

    pub fn is_leaf(&self) -> bool {
        !self.is_internal()
    }

    pub fn is_leaf_outside(&self) -> bool {
        match self {
            Node::Leaf(false) => true,
            _ => false,
        }
    }

    pub fn is_leaf_inside(&self) -> bool {
        match self {
            Node::Leaf(true) => true,
            _ => false,
        }
    }
}

#[derive(Clone, Debug)]
pub struct BspTree<F> {
    nodes: Vec<Node<F>>,
    bounding_shape: ConvexShape<F>,
}

type SiblingMapping = HashMap<PlaneIndex, NodeIndex>;

#[derive(Copy, Clone, Debug)]
pub enum ParentUpdate {
    None,
    Front(NodeIndex),
    Back(NodeIndex),
    Replace(NodeIndex),
}

pub struct OuterFace<F> {
    pub plane: Plane<F>,
    pub points: BTreeSet<Point<F>>,
}

impl<F> BspTree<F>
where
    F: PrimInt + Signed + Euclid + AsPrimitive<f64> + Debug + Hash,
{
    pub fn new(r_bounding_box: F) -> BspTree<F> {
        BspTree {
            bounding_shape: ConvexShape::bounding_box(r_bounding_box, -r_bounding_box),
            nodes: vec![Node::Leaf(true)],
        }
    }

    pub fn with_bounding_shape(bounding_shape: ConvexShape<F>) -> BspTree<F> {
        BspTree {
            bounding_shape,
            nodes: vec![Node::Leaf(true)],
        }
    }

    pub fn size(&self) -> usize {
        self.nodes.len()
    }

    pub fn bounding_shape(&self) -> &ConvexShape<F> {
        &self.bounding_shape
    }

    pub fn node(&self, index: NodeIndex) -> Option<&Node<F>> {
        self.nodes.get(index)
    }

    /// iter subtree at index
    pub fn iter_subtree(&self, index: NodeIndex) -> impl Iterator<Item = NodeIndex> + '_ {
        TreeDepthFirstIter::new(index, |node: &usize| match self.nodes[*node] {
            Node::Internal(internal) => vec![internal.front, internal.back],
            Node::Leaf(_) => vec![],
        })
    }

    /// iter subtree leafs at index
    pub fn iter_subtree_leafs(&self, index: NodeIndex) -> impl Iterator<Item = NodeIndex> + '_ {
        self.iter_subtree(index)
            .filter(|node_id| self.nodes[*node_id].is_leaf())
    }

    /// iter subtree leafs at index
    pub fn iter_subtree_inner_leafs(&self, index: NodeIndex) -> impl Iterator<Item = NodeIndex> + '_ {
        self.iter_subtree(index).filter(|node_id| {
            if let Node::Leaf(true) = self.nodes[*node_id] {
                true
            } else {
                false
            }
        })
    }

    /// accumulate shapes and iterate over leaf nodes with shapes
    pub fn iter_shapes(&self) -> impl Iterator<Item = (NodeIndex, ConvexShape<F>)> + '_ {
        let start_node = (0, self.bounding_shape.clone());
        TreeDepthFirstIter::new(start_node, |node: &(NodeIndex, ConvexShape<F>)| {
            let (node_id, shape) = node;
            match self.nodes[*node_id] {
                Node::Internal(internal) => match shape.split(internal.plane) {
                    SplitResult::Front(front) => vec![(internal.front, front)],
                    SplitResult::Back(back) => vec![(internal.back, back)],
                    SplitResult::Split(front, back) => vec![(internal.front, front), (internal.back, back)],
                },
                Node::Leaf(_) => vec![],
            }
        })
    }

    pub fn iter_leafs_with_shapes(&self) -> impl Iterator<Item = (NodeIndex, ConvexShape<F>)> + '_ {
        self.iter_shapes()
            .filter(|(node_id, _shape)| self.nodes[*node_id].is_leaf())
    }

    /// accumulate shapes and iterate over inner leaf nodes with shapes
    pub fn iter_inner_leafs_with_shapes(&self) -> impl Iterator<Item = (NodeIndex, ConvexShape<F>)> + '_ {
        self.iter_shapes().filter(|(node_id, _shape)| {
            if let Node::Leaf(true) = self.nodes[*node_id] {
                true
            } else {
                false
            }
        })
    }

    /// accumulate shapes and iterate over inner leaf nodes with shapes
    pub fn iter_outer_leafs_with_shapes(&self) -> impl Iterator<Item = (NodeIndex, ConvexShape<F>)> + '_ {
        self.iter_shapes().filter(|(node_id, _shape)| {
            if let Node::Leaf(false) = self.nodes[*node_id] {
                true
            } else {
                false
            }
        })
    }

    /// iter with sibling_mapping for each shape, which maps the plane id of the shape to ist sibling node in the bsp tree
    /// NOTE: expects non-splitting planes to be pruned before this function is called
    pub fn iter_shapes_with_parent_and_sibling_mapping(
        &self,
    ) -> impl Iterator<Item = (NodeIndex, ConvexShape<F>, Option<NodeIndex>, SiblingMapping)> + '_ {
        let start_node = (0, self.bounding_shape.clone(), None, HashMap::new());
        TreeDepthFirstIter::new(
            start_node,
            |node: &(NodeIndex, ConvexShape<F>, Option<NodeIndex>, SiblingMapping)| {
                let (node_id, shape, _, sibling_mapping) = node;
                match self.nodes[*node_id] {
                    Node::Internal(internal) => match shape.split(internal.plane) {
                        // SplitResult::Front/Back should be unreachable because non-splitting planes should have been pruned before calling this function.
                        SplitResult::Front(front) => {
                            vec![(internal.front, front, Some(*node_id), sibling_mapping.clone())]
                        }
                        SplitResult::Back(back) => {
                            vec![(internal.back, back, Some(*node_id), sibling_mapping.clone())]
                        }
                        SplitResult::Split(front, back) => {
                            let plane_id = shape.last_cutting_plane_index();
                            let mut front_sibling_mapping = sibling_mapping.clone();
                            front_sibling_mapping.insert(plane_id, internal.back);

                            let mut back_sibling_mapping = sibling_mapping.clone();
                            back_sibling_mapping.insert(plane_id, internal.front);

                            vec![
                                (internal.front, front, Some(*node_id), front_sibling_mapping),
                                (internal.back, back, Some(*node_id), back_sibling_mapping),
                            ]
                        }
                    },
                    Node::Leaf(_) => vec![],
                }
            },
        )
    }

    /// for pruning iteration; ParentUpdate is what needs to be done to the parent node to correctly connect the new tree
    fn iter_subtree_shapes_with_parent_update(
        &self,
        start_node: (NodeIndex, ConvexShape<F>, ParentUpdate),
    ) -> impl Iterator<Item = (NodeIndex, ConvexShape<F>, ParentUpdate)> + '_ {
        TreeDepthFirstIter::new(start_node, |node: &(NodeIndex, ConvexShape<F>, ParentUpdate)| {
            fn _children<F>(
                tree: &BspTree<F>,
                check_node_id: NodeIndex,
                parent_id: NodeIndex,
                shape: &ConvexShape<F>,
            ) -> Vec<(NodeIndex, ConvexShape<F>, ParentUpdate)>
            where
                F: PrimInt + Signed + AsPrimitive<f64> + Debug + Hash,
            {
                match tree.nodes[check_node_id] {
                    Node::Internal(internal) => match shape.split(internal.plane) {
                        SplitResult::Front(front) => {
                            if let Node::Leaf(_) = tree.nodes[internal.front] {
                                vec![(internal.front, front, ParentUpdate::Replace(parent_id))]
                            } else {
                                _children(tree, internal.front, parent_id, &front)
                            }
                        }
                        SplitResult::Back(back) => {
                            if let Node::Leaf(_) = tree.nodes[internal.back] {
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
                    Node::Leaf(_) => vec![],
                }
            }
            let (node_id, shape, _parent_update) = node;
            _children(self, *node_id, *node_id, shape)
        })
    }

    pub fn outer_faces(&self) -> Vec<OuterFace<F>> {
        let leaf_shapes_cache: HashMap<_, _> = self.iter_leafs_with_shapes().collect();
        let mut outer_faces = Vec::<OuterFace<F>>::new();
        let mut colinear_plane_count = 0;

        // collect all  polygons
        for (node_id, shape, parent_id, sibling_mapping) in self
            .iter_shapes_with_parent_and_sibling_mapping()
            .filter(|(node_id, _shape, _parent_id, _sibling_mapping)| self.nodes[*node_id].is_leaf_inside())
        {
            for (plane_id, face_polygon) in shape.iter_face_polygons() {
                let plane = *shape.plane(plane_id);
                let outwards_facing_plane = if shape.plane_normal_facing_out(&plane) {
                    plane
                } else {
                    plane.inverse()
                };

                if plane_id < self.bounding_shape().n_planes() {
                    // extra checks for planes that are part of the bounding shape since they are not inserted into the sibling_mapping.
                    outer_faces.push(OuterFace {
                        plane: outwards_facing_plane,
                        points: BTreeSet::from_iter(face_polygon.points()),
                    });
                } else {
                    let other_plane_ids: Vec<_> = face_polygon
                        .plane_ids()
                        .filter(|id| **id != plane_id)
                        .copied()
                        .collect();
                    // cut polygons against outer sibling shapes.
                    // get all outer leafs in the sibling tree that are on the outside, but contain the plane of the current shape
                    // xxxx| outer polygon
                    // xxxx| |   outside leaf from sibling tree
                    // xxxx| v
                    //------------ <-- inner polygon
                    //xxx shape xxx
                    let sibling_id = sibling_mapping[&plane_id];
                    let sibling_outer_leaf_shapes: Vec<_> = self
                        .iter_subtree(sibling_id)
                        .filter_map(|index| {
                            let shape = leaf_shapes_cache.get(&index)?;
                            if self.node(index)?.is_leaf_outside() && shape.contains_plane_id(plane_id) {
                                Some((index, shape))
                            } else {
                                None
                            }
                        })
                        .collect();

                    //let sibling_inner_leaf_shapes: Vec<_> = self
                    //    .iter_subtree(sibling_id)
                    //    .filter_map(|index| {
                    //        let shape = leaf_shapes_cache.get(&index)?;
                    //        if self.node(index)?.is_leaf_inside() && shape.contains_plane_id(plane_id) {
                    //            Some((index, shape))
                    //        } else {
                    //            None
                    //        }
                    //    })
                    //    .collect();

                    for (sibling_outer_leaf_id, sibling_outer_leaf_shape) in sibling_outer_leaf_shapes.iter() {
                        if let Some(cut_face) =
                            face_polygon.intersect_face_polygons(&sibling_outer_leaf_shape, plane_id, plane_id)
                        {
                            if let Some(first_point) = cut_face.point_entries().first() {
                                let mut points = BTreeSet::from_iter(cut_face.points());

                                // remove colinear shapes
                                let mut colinear = false;
                                for test_plane_id in first_point
                                    .1
                                    .into_iter()
                                    .filter(|test_plane_id| *test_plane_id != plane_id)
                                {
                                    let test_plane = cut_face.plane(test_plane_id);
                                    if points.iter().all(|point| point.classify(test_plane) == F::zero()) {
                                        colinear_plane_count += 1;
                                        colinear = true;
                                        break;
                                    }
                                }

                                for (_id, reprune_shape) in sibling_outer_leaf_shapes
                                    .iter()
                                    .filter(|(id, _)| id != sibling_outer_leaf_id)
                                //.chain(sibling_inner_leaf_shapes.iter())
                                {
                                    // cut against other leaf shape and append resulting points to remove t shaped connections-
                                    if let Some(cut_cut_face) =
                                        cut_face.intersect_face_polygons(&reprune_shape, plane_id, plane_id)
                                    {
                                        points.extend(cut_cut_face.points());
                                    }
                                }

                                for (_id, other_plane_id, reprune_shape) in
                                    other_plane_ids.iter().flat_map(|other_plane_id| {
                                        let sibling_id = sibling_mapping[other_plane_id];
                                        self.iter_subtree_leafs(sibling_id).filter_map(|node_id| {
                                            Some((node_id, *other_plane_id, leaf_shapes_cache.get(&node_id)?))
                                        })
                                    })
                                {
                                    if let Some(cut_cut_face) =
                                        cut_face.intersect_face_polygons(&reprune_shape, plane_id, plane_id)
                                    {
                                        points.extend(cut_cut_face.points());
                                    }
                                }

                                if !colinear {
                                    outer_faces.push(OuterFace {
                                        plane: outwards_facing_plane,
                                        points,
                                    });
                                }
                            }
                        }
                    }
                }
            }
        }

        dbg!(colinear_plane_count);
        println!("outer faces finished ~~~");
        outer_faces
    }

    /// recursively merge nodes that contain same location leaf nodes ((in, in) or (out, out))
    fn merge_suboptimal_leafs(&mut self) {
        loop {
            let merge_nodes: Vec<_> = self
                .nodes
                .iter()
                .enumerate()
                .filter_map(|(node_id, node)| match node {
                    Node::Internal(internal) => match (self.nodes[internal.front], self.nodes[internal.back]) {
                        (Node::Leaf(true), Node::Leaf(true)) => Some((node_id, true)),
                        (Node::Leaf(false), Node::Leaf(false)) => Some((node_id, false)),
                        _ => None,
                    },
                    Node::Leaf(_) => None,
                })
                .collect();

            if merge_nodes.len() == 0 {
                break;
            }

            //TODO: perf: iter only merge_nodes in next iteration
            for (node_id, is_inside) in merge_nodes {
                self.nodes[node_id] = Node::Leaf(is_inside)
            }
        }
    }

    /// collapses all nodes with non-cutting planes
    fn collapse_non_cutting_nodes(&mut self) {
        *self = self.intersect_with_convex_shape(&self.bounding_shape);
    }

    /// collapses all non-cutting nodes wrt. the input shape
    fn intersect_with_convex_shape(&self, shape: &ConvexShape<F>) -> BspTree<F> {
        let mut pruned_nodes = Vec::new();
        let mut index_mapping = HashMap::new(); // index mapping from old to new index

        let start_node = (0, shape.clone(), ParentUpdate::None);
        let mut new_index = 0;

        // collapse_non_cutting_nodes nodes into pruned_nodes and collect index change into index_mapping
        for (old_index, _shape, update_parent) in self.iter_subtree_shapes_with_parent_update(start_node) {
            match update_parent {
                ParentUpdate::None => {
                    index_mapping.insert(old_index, new_index);
                    pruned_nodes.push(self.nodes[old_index]);
                    new_index += 1;
                }
                ParentUpdate::Front(parent_id) => {
                    index_mapping.insert(old_index, new_index);
                    pruned_nodes.push(self.nodes[old_index]);
                    pruned_nodes[index_mapping[&parent_id]].unwrap_internal_mut().front = new_index;
                    new_index += 1;
                }
                ParentUpdate::Back(parent_id) => {
                    index_mapping.insert(old_index, new_index);
                    pruned_nodes.push(self.nodes[old_index]);
                    pruned_nodes[index_mapping[&parent_id]].unwrap_internal_mut().back = new_index;
                    new_index += 1;
                }
                ParentUpdate::Replace(parent_id) => {
                    pruned_nodes[index_mapping[&parent_id]] = self.nodes[old_index];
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
                Node::Leaf(_) => (),
                Node::Internal(node) => {
                    node.front += root_index;
                    node.back += root_index;
                }
            };
        }
    }

    /// computes the intersection of self with other
    /// at each inner leaf shape of self, add the bsp tree of other, intersected with the leaf shape.
    pub fn intersect(&mut self, other: BspTree<F>) {
        assert![!other.nodes.is_empty()];
        let inner_leafs: Vec<_> = self.iter_inner_leafs_with_shapes().collect(); // TODO: cached
        for (leaf_id, leaf_shape) in inner_leafs {
            //let is_inside = if let Node::Leaf(true) = self.nodes[leaf_id] {
            //    true
            //} else {
            //    false
            //};

            let mut pruned_tree = other.intersect_with_convex_shape(&leaf_shape);

            //if !is_inside {
            //    pruned_tree.set_is_inside_for_all_leafs(false);
            //}

            if !pruned_tree.nodes.is_empty() {
                let base_index = self.nodes.len() - 1;
                pruned_tree.increase_root_index(base_index);
                self.nodes[leaf_id] = pruned_tree.nodes[0]; // insert the root at current leaf location
                self.nodes.extend(pruned_tree.nodes.into_iter().skip(1)); // append the remaining nodes at the end
            }
        }
        //self.merge_suboptimal_leafs(); //NOTE: removed for now so we can extract the connectivity of the boundary polygons correctly. (by only cutting against the sibling node)
        self.collapse_non_cutting_nodes();
    }

    /// negates is_inside for all leafs
    pub fn negate(&mut self) {
        for node in self.nodes.iter_mut() {
            match node {
                Node::Leaf(is_inside) => *is_inside = !*is_inside,
                Node::Internal(_) => {}
            };
        }
    }

    /// set is_inside for all leafs to value
    pub fn set_is_inside_for_all_leafs(&mut self, value: bool) {
        for node in self.nodes.iter_mut() {
            match node {
                Node::Leaf(is_inside) => *is_inside = value,
                Node::Internal(_) => {}
            };
        }
    }

    /// !(!self & !other)
    pub fn union(&mut self, other: BspTree<F>) {
        assert![!other.nodes.is_empty()];
        let outer_leafs: Vec<_> = self.iter_outer_leafs_with_shapes().collect(); // TODO: cached
        for (leaf_id, leaf_shape) in outer_leafs {
            let mut pruned_tree = other.intersect_with_convex_shape(&leaf_shape);
            if !pruned_tree.nodes.is_empty() {
                let base_index = self.nodes.len() - 1;
                pruned_tree.increase_root_index(base_index);
                self.nodes[leaf_id] = pruned_tree.nodes[0]; // insert the root at current leaf location
                self.nodes.extend(pruned_tree.nodes.into_iter().skip(1)); // append the remaining nodes at the end
            }
        }
        //self.merge_suboptimal_leafs(); //NOTE: removed for now so we can extract the connectivity of the boundary polygons correctly. (by only cutting against the sibling node)
        self.collapse_non_cutting_nodes();
    }

    /// self & !other
    pub fn subtract(&mut self, mut other: BspTree<F>) {
        other.negate();
        self.intersect(other);
    }

    /// computes the plane cut of self by cut_plane
    pub fn cut(&mut self, cut_plane: Plane<F>) {
        let mut cut_tree = BspTree::<F>::with_bounding_shape(self.bounding_shape().clone());
        cut_tree.nodes = vec![
            Node::Internal(Internal {
                plane: cut_plane,
                front: 1,
                back: 2,
            }),
            Node::Leaf(false),
            Node::Leaf(true),
        ];
        self.intersect(cut_tree);
    }

    /// translates the bsp tree by x, y, z
    pub fn translate(&mut self, x: F, y: F, z: F) {
        for node in self.nodes.iter_mut() {
            match node {
                Node::Internal(node) => node.plane.translate(x, y, z),
                Node::Leaf(_) => (),
            }
        }
    }

    // TODO: rotate, scale, shear etc
}
