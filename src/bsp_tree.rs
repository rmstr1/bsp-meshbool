use crate::convex_shape::{ConvexShape, PlaneIndex, SplitResult};
use crate::indexed_tree_traversal::Tree;
use crate::plane::Plane;
use crate::polymesh::PolyMesh;
use num_traits::{AsPrimitive, PrimInt, Signed};
use std::collections::HashMap;

type NodeIndex = usize;

#[derive(Copy, Clone, Debug)]
enum Node<F>
where
    F: PrimInt + Signed + AsPrimitive<f64> + core::fmt::Debug,
{
    Internal(Internal<F>),
    Leaf(bool),
}

#[derive(Copy, Clone, Debug)]
struct Internal<F>
where
    F: PrimInt + Signed + AsPrimitive<f64> + core::fmt::Debug,
{
    plane: Plane<F>,
    front: NodeIndex,
    back: NodeIndex,
}

impl<F> Node<F>
where
    F: PrimInt + Signed + AsPrimitive<f64> + core::fmt::Debug,
{
    fn unwrap_internal_mut(&mut self) -> &mut Internal<F> {
        match self {
            Node::Internal(node) => node,
            _ => panic!(),
        }
    }

    fn is_internal(&self) -> bool {
        match self {
            Node::Internal(_) => true,
            _ => false,
        }
    }

    fn is_leaf(&self) -> bool {
        !self.is_internal()
    }

    fn is_leaf_inside(&self) -> bool {
        match self {
            Node::Leaf(true) => true,
            _ => false,
        }
    }

    fn is_leaf_outside(&self) -> bool {
        match self {
            Node::Leaf(false) => true,
            _ => false,
        }
    }
}

#[derive(Clone, Debug)]
pub struct BspTree<F>
where
    F: PrimInt + Signed + AsPrimitive<f64> + core::fmt::Debug,
{
    nodes: Vec<Node<F>>,
    bounding_shape: ConvexShape<F>,
}

impl<F> Tree<NodeIndex> for BspTree<F>
where
    F: PrimInt + Signed + AsPrimitive<f64> + core::fmt::Debug,
{
    fn children(&self, node: &NodeIndex) -> Vec<NodeIndex> {
        match self.nodes[*node] {
            Node::Internal(internal) => vec![internal.front, internal.back],
            Node::Leaf(_) => vec![],
        }
    }
}

impl<F> Tree<(NodeIndex, ConvexShape<F>)> for BspTree<F>
where
    F: PrimInt + Signed + AsPrimitive<f64> + core::fmt::Debug,
{
    fn children(&self, node: &(NodeIndex, ConvexShape<F>)) -> Vec<(NodeIndex, ConvexShape<F>)> {
        let (node_id, shape) = node;
        match self.nodes[*node_id] {
            Node::Internal(internal) => match shape.split(internal.plane) {
                SplitResult::Front(_) => panic!(), //vec![(internal.front, front)],
                SplitResult::Back(_) => panic!(),  //vec![(internal.back, back)],
                SplitResult::Split(front, back) => vec![(internal.front, front), (internal.back, back)],
            },
            Node::Leaf(_) => vec![],
        }
    }
}

// iter with sibling ref
impl<F> Tree<(NodeIndex, Option<NodeIndex>, ConvexShape<F>)> for BspTree<F>
where
    F: PrimInt + Signed + AsPrimitive<f64> + core::fmt::Debug,
{
    fn children(
        &self,
        node: &(NodeIndex, Option<NodeIndex>, ConvexShape<F>),
    ) -> Vec<(NodeIndex, Option<NodeIndex>, ConvexShape<F>)> {
        let (node_id, _sibling_index, shape) = node;
        match self.nodes[*node_id] {
            Node::Internal(internal) => match shape.split(internal.plane) {
                SplitResult::Front(_) => panic!(), //vec![(internal.front, None, front)],
                SplitResult::Back(_) => panic!(),  //vec![(internal.back, None, back)],
                SplitResult::Split(front, back) => vec![
                    (internal.front, Some(internal.back), front),
                    (internal.back, Some(internal.front), back),
                ],
            },
            Node::Leaf(_) => vec![],
        }
    }
}

type SiblingMapping = HashMap<PlaneIndex, NodeIndex>;

/// iter with sibling_mapping for each shape, which maps the plane id of the shape to ist sibling node in the bsp tree
impl<F> Tree<(NodeIndex, SiblingMapping, ConvexShape<F>)> for BspTree<F>
where
    F: PrimInt + Signed + AsPrimitive<f64> + core::fmt::Debug,
{
    fn children(
        &self,
        node: &(NodeIndex, SiblingMapping, ConvexShape<F>),
    ) -> Vec<(NodeIndex, SiblingMapping, ConvexShape<F>)> {
        let (node_id, sibling_mapping, shape) = node;
        match self.nodes[*node_id] {
            Node::Internal(internal) => match shape.split(internal.plane) {
                SplitResult::Front(_) => panic!(), // should be pruned before?? //vec![(internal.front, sibling_mapping.clone(), shape)],
                SplitResult::Back(_) => panic!(), // should be pruned before?? //vec![(internal.back, sibling_mapping.clone(), shape)],
                SplitResult::Split(front, back) => {
                    let plane_id = shape.last_cutting_plane_index();
                    let mut front_sibling_mapping = sibling_mapping.clone();
                    front_sibling_mapping.insert(plane_id, internal.back);

                    let mut back_sibling_mapping = sibling_mapping.clone();
                    back_sibling_mapping.insert(plane_id, internal.front);

                    vec![
                        (internal.front, front_sibling_mapping, front),
                        (internal.back, back_sibling_mapping, back),
                    ]
                }
            },
            Node::Leaf(_) => vec![],
        }
    }
}

#[derive(Copy, Clone, Debug)]
pub enum UpdateParent {
    None,
    Front(NodeIndex),
    Back(NodeIndex),
    Replace(NodeIndex),
}

/// for pruning iteration; UpdateParent is what needs to be done to the parent node to correctly connect the new tree
impl<F> Tree<(NodeIndex, UpdateParent, ConvexShape<F>)> for BspTree<F>
where
    F: PrimInt + Signed + AsPrimitive<f64> + core::fmt::Debug,
{
    fn children(
        &self,
        node: &(NodeIndex, UpdateParent, ConvexShape<F>),
    ) -> Vec<(NodeIndex, UpdateParent, ConvexShape<F>)> {
        fn _children<F>(
            tree: &BspTree<F>,
            check_node_id: NodeIndex,
            parent_id: NodeIndex,
            shape: &ConvexShape<F>,
        ) -> Vec<(NodeIndex, UpdateParent, ConvexShape<F>)>
        where
            F: PrimInt + Signed + AsPrimitive<f64> + core::fmt::Debug,
        {
            match tree.nodes[check_node_id] {
                Node::Internal(internal) => match shape.split(internal.plane) {
                    SplitResult::Front(front) => {
                        if let Node::Leaf(_) = tree.nodes[internal.front] {
                            vec![(internal.front, UpdateParent::Replace(parent_id), front)]
                        } else {
                            _children(tree, internal.front, parent_id, &front)
                        }
                    }
                    SplitResult::Back(back) => {
                        if let Node::Leaf(_) = tree.nodes[internal.back] {
                            vec![(internal.back, UpdateParent::Replace(parent_id), back)]
                        } else {
                            _children(tree, internal.back, parent_id, &back)
                        }
                    }
                    SplitResult::Split(front, back) => {
                        if parent_id == check_node_id {
                            vec![
                                (internal.front, UpdateParent::Front(parent_id), front),
                                (internal.back, UpdateParent::Back(parent_id), back),
                            ]
                        } else {
                            // Some non-splitting nodes were between parent_id and check_node_id; therefore replace parent_id with this node
                            // NOTE: split() is called again on this note in a later iteration!
                            vec![(check_node_id, UpdateParent::Replace(parent_id), shape.clone())]
                        }
                    }
                },
                Node::Leaf(_) => vec![],
            }
        }
        let (node_id, _parent, shape) = node;
        _children(self, *node_id, *node_id, shape)
    }
}

impl<F> BspTree<F>
where
    F: PrimInt + Signed + AsPrimitive<f64> + core::fmt::Debug,
{
    pub fn new(r_bounding_box: F) -> BspTree<F> {
        BspTree {
            bounding_shape: ConvexShape::bounding_box(r_bounding_box, -r_bounding_box),
            nodes: vec![Node::Leaf(true)],
        }
    }

    pub fn size(&self) -> usize {
        self.nodes.len()
    }

    pub fn iter_leafs_with_shapes(&self) -> impl Iterator<Item = (NodeIndex, ConvexShape<F>)> + '_ {
        let start_node = (0, self.bounding_shape.clone());
        self.iter_breadth_first(start_node)
            .filter(|(index, _shape)| self.nodes[*index].is_leaf())
    }

    pub fn iter_inner_leafs_with_shapes(&self) -> impl Iterator<Item = (NodeIndex, ConvexShape<F>)> + '_ {
        let start_node = (0, self.bounding_shape.clone());
        self.iter_breadth_first(start_node).filter(|(index, _shape)| {
            if let Node::Leaf(true) = self.nodes[*index] {
                true
            } else {
                false
            }
        })
    }

    pub fn iter_leafs_with_sibling_mapping_and_shapes(
        &self,
    ) -> impl Iterator<Item = (bool, SiblingMapping, ConvexShape<F>)> + '_ {
        let start_node = (0, HashMap::new(), self.bounding_shape.clone());
        self.iter_breadth_first(start_node)
            .filter_map(|(index, sibling_mapping, shape)| {
                if let Node::Leaf(is_inside) = self.nodes[index] {
                    Some((is_inside, sibling_mapping, shape))
                } else {
                    None
                }
            })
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

    /// collapses all non-cuttiong nodes
    pub fn collapse_non_cutting_nodes(&mut self) {
        *self = self.collapse_nodes_by_shape(&self.bounding_shape);
    }

    /// collapses all non-cutting nodes wrt. the input shape
    fn collapse_nodes_by_shape(&self, shape: &ConvexShape<F>) -> BspTree<F> {
        let mut pruned_nodes = Vec::new();
        let mut index_mapping = HashMap::new(); // index mapping from old to new index

        let start_node = (0, UpdateParent::None, shape.clone());
        let mut new_index = 0;

        // collapse_non_cutting_nodes nodes into pruned_nodes and collect index change into index_mapping
        for (old_index, update_parent, _shape) in self.iter_breadth_first(start_node) {
            match update_parent {
                UpdateParent::None => {
                    index_mapping.insert(old_index, new_index);
                    pruned_nodes.push(self.nodes[old_index]);
                    new_index += 1;
                }
                UpdateParent::Front(parent_id) => {
                    index_mapping.insert(old_index, new_index);
                    pruned_nodes.push(self.nodes[old_index]);
                    pruned_nodes[index_mapping[&parent_id]].unwrap_internal_mut().front = new_index;
                    new_index += 1;
                }
                UpdateParent::Back(parent_id) => {
                    index_mapping.insert(old_index, new_index);
                    pruned_nodes.push(self.nodes[old_index]);
                    pruned_nodes[index_mapping[&parent_id]].unwrap_internal_mut().back = new_index;
                    new_index += 1;
                }
                UpdateParent::Replace(parent_id) => {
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

    pub fn intersect(&mut self, other: BspTree<F>) {
        assert![!other.nodes.is_empty()];
        let leaf_shapes: Vec<_> = self.iter_inner_leafs_with_shapes().collect();
        for (index, shape) in leaf_shapes {
            let mut pruned_tree = other.collapse_nodes_by_shape(&shape);
            if pruned_tree.nodes.len() >= 1 {
                let base_index = self.nodes.len() - 1;
                pruned_tree.increase_root_index(base_index);
                self.nodes[index] = pruned_tree.nodes[0]; // insert the root at current leaf location
                self.nodes.extend(pruned_tree.nodes.into_iter().skip(1)); // append the remaining nodes at the end
            }
        }
        self.merge_suboptimal_end_nodes();
        self.collapse_non_cutting_nodes();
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
            match node {
                Node::Leaf(is_inside) => *is_inside = !*is_inside,
                Node::Internal(_) => {}
            };
        }
    }

    pub fn cut(&mut self, cut_plane: Plane<F>) {
        let mut cut_tree = BspTree::<F>::new(F::one());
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

    pub fn translate(&mut self, x: F, y: F, z: F) {
        for node in self.nodes.iter_mut() {
            match node {
                Node::Internal(node) => node.plane.translate(x, y, z),
                Node::Leaf(_) => (),
            }
        }
    }

    /// recursively merge nodes that contain same location leaf nodes ((in, in) or (out, out))
    pub fn merge_suboptimal_end_nodes(&mut self) {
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

    pub fn to_poly_mesh(&self) -> PolyMesh {
        let mut polymesh = PolyMesh::new();

        let leaf_shapes_cache: HashMap<_, _> = self.iter_leafs_with_shapes().collect();

        for (is_inside, sibling_mapping, shape) in self.iter_leafs_with_sibling_mapping_and_shapes() {
            let shape_center = shape.calc_center_f64();

            for (plane_id, face_polygon) in shape.get_face_polygons() {
                if plane_id < self.bounding_shape.n_planes() {
                    // extra checks for planes that are part of the bounding shape since they are not inserted into the sibling_mapping.
                    if is_inside {
                        polymesh.add_face(*shape.plane(plane_id), face_polygon.hom_points(), shape_center, true);
                    }
                } else {
                    let sibling_index = sibling_mapping[&plane_id];
                    if is_inside {
                        // all leafs in the sibling tree that contain this face must be at the other side (in->out or out->in) of the currently tested shape
                        for sibling_leaf_shape in self.iter_breadth_first(sibling_index).filter_map(|node_id| {
                            // filter all nodes that are leafs, contain the plane[plane_id] and intersect the currently tested face
                            leaf_shapes_cache.get(&node_id).and_then(|shape| {
                                if self.nodes[node_id].is_leaf_outside() && shape.contains_plane_id(plane_id) {
                                    Some(shape)
                                } else {
                                    None
                                }
                            })
                        }) {
                            // cut face polygon against sibling leaf polygons in same plane and add the resulting polygons.
                            let other_polygon = sibling_leaf_shape.get_face_polygon_from_plane_index(plane_id).unwrap();
                            if let Some(cut_face) = face_polygon.cut_by_polygon_on_plane(&other_polygon, plane_id) {
                                polymesh.add_face(*shape.plane(plane_id), cut_face.hom_points(), shape_center, true)
                            }
                        }
                    }
                }
            }
        }
        polymesh
    }
}
