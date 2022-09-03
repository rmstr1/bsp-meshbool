use crate::convex_shape::{ConvexShape, PlaneIndex, SplitResult};
use crate::indexed_tree_traversal::Tree;
use crate::plane::Plane;
use crate::polymesh::PolyMesh;
use num_traits::{AsPrimitive, PrimInt, Signed};
use std::collections::HashMap;

type BspIndex = usize;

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
    front: BspIndex,
    back: BspIndex,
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
        match self {
            Node::Leaf(_) => true,
            _ => false,
        }
    }

    fn is_leaf_at_side(&self, at_side: bool) -> bool {
        match self {
            Node::Leaf(is_inside) => *is_inside == at_side,
            _ => false,
        }
    }

    fn is_leaf_inside(&self) -> bool {
        match self {
            Node::Leaf(is_inside) => *is_inside,
            _ => false,
        }
    }

    fn is_leaf_outside(&self) -> bool {
        match self {
            Node::Leaf(is_inside) => !is_inside,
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

impl<F> Tree<BspIndex> for BspTree<F>
where
    F: PrimInt + Signed + AsPrimitive<f64> + core::fmt::Debug,
{
    fn children(&self, node: &BspIndex) -> Vec<BspIndex> {
        match self.nodes[*node] {
            Node::Internal(internal) => vec![internal.front, internal.back],
            Node::Leaf(_) => vec![],
        }
    }
}

impl<F> Tree<(BspIndex, ConvexShape<F>)> for BspTree<F>
where
    F: PrimInt + Signed + AsPrimitive<f64> + core::fmt::Debug,
{
    fn children(&self, node: &(BspIndex, ConvexShape<F>)) -> Vec<(BspIndex, ConvexShape<F>)> {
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
impl<F> Tree<(BspIndex, Option<BspIndex>, ConvexShape<F>)> for BspTree<F>
where
    F: PrimInt + Signed + AsPrimitive<f64> + core::fmt::Debug,
{
    fn children(
        &self,
        node: &(BspIndex, Option<BspIndex>, ConvexShape<F>),
    ) -> Vec<(BspIndex, Option<BspIndex>, ConvexShape<F>)> {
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

type SiblingMapping = HashMap<PlaneIndex, (BspIndex, BspIndex)>;

/// iter with sibling_mapping for each shape, which maps the plane id of the shape to ist sibling node in the bsp tree
impl<F> Tree<(BspIndex, SiblingMapping, ConvexShape<F>)> for BspTree<F>
where
    F: PrimInt + Signed + AsPrimitive<f64> + core::fmt::Debug,
{
    fn children(
        &self,
        node: &(BspIndex, SiblingMapping, ConvexShape<F>),
    ) -> Vec<(BspIndex, SiblingMapping, ConvexShape<F>)> {
        let (node_id, sibling_mapping, shape) = node;
        match self.nodes[*node_id] {
            Node::Internal(internal) => match shape.split(internal.plane) {
                SplitResult::Front(_) => panic!(), // should be pruned before?? //vec![(internal.front, sibling_mapping.clone(), shape)],
                SplitResult::Back(_) => panic!(), // should be pruned before?? //vec![(internal.back, sibling_mapping.clone(), shape)],
                SplitResult::Split(front, back) => {
                    let plane_id = shape.last_cutting_plane_index();
                    let mut front_sibling_mapping = sibling_mapping.clone();
                    front_sibling_mapping.insert(plane_id, (*node_id, internal.back));

                    let mut back_sibling_mapping = sibling_mapping.clone();
                    back_sibling_mapping.insert(plane_id, (*node_id, internal.front));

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
    Front(BspIndex),
    Back(BspIndex),
    Replace(BspIndex),
}

/// for pruning iteration; UpdateParent is what needs to be done to the parent node to correctly connect the new tree
impl<F> Tree<(BspIndex, UpdateParent, ConvexShape<F>)> for BspTree<F>
where
    F: PrimInt + Signed + AsPrimitive<f64> + core::fmt::Debug,
{
    fn children(
        &self,
        node: &(BspIndex, UpdateParent, ConvexShape<F>),
    ) -> Vec<(BspIndex, UpdateParent, ConvexShape<F>)> {
        fn _children<F>(
            tree: &BspTree<F>,
            check_node_id: BspIndex,
            parent_id: BspIndex,
            shape: &ConvexShape<F>,
        ) -> Vec<(BspIndex, UpdateParent, ConvexShape<F>)>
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

    pub fn iter_leafs_at(&self, index: BspIndex) -> impl Iterator<Item = BspIndex> + '_ {
        self.iter_breadth_first(index)
            .filter(|index| self.nodes[*index].is_leaf())
    }

    pub fn iter_inner_leafs_at(&self, index: BspIndex) -> impl Iterator<Item = BspIndex> + '_ {
        self.iter_breadth_first(index)
            .filter(|index| self.nodes[*index].is_leaf_inside())
    }

    pub fn iter_outer_leafs_at(&self, index: BspIndex) -> impl Iterator<Item = BspIndex> + '_ {
        self.iter_breadth_first(index)
            .filter(|index| self.nodes[*index].is_leaf_outside())
    }

    pub fn iter_leafs_with_shapes(&self) -> impl Iterator<Item = (BspIndex, ConvexShape<F>)> + '_ {
        let start_node = (0, self.bounding_shape.clone());
        self.iter_breadth_first(start_node)
            .filter(|(index, _shape)| self.nodes[*index].is_leaf())
    }

    pub fn iter_inner_leafs_with_shapes(&self) -> impl Iterator<Item = (BspIndex, ConvexShape<F>)> + '_ {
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

    fn all_leafs_in_out(&self, index: BspIndex, inside: bool) -> bool {
        let start_node = index;
        let filtered: Vec<_> = self
            .iter_breadth_first(start_node)
            .filter_map(|index| {
                if let Node::Leaf(is_inside) = self.nodes[index] {
                    Some(is_inside)
                } else {
                    None
                }
            })
            .collect();
        !filtered.is_empty() && filtered.into_iter().all(|is_inside| is_inside == inside)
    }

    fn all_leafs_inside(&self, index: BspIndex) -> bool {
        self.all_leafs_in_out(index, true)
    }

    fn all_leafs_outside(&self, index: BspIndex) -> bool {
        self.all_leafs_in_out(index, false)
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

    /// removes all non-cuttiong nodes
    pub fn prune(&mut self) {
        *self = self.pruned_by_shape(&self.bounding_shape);
    }

    /// prunes all planes not intersecting shape
    fn pruned_by_shape(&self, shape: &ConvexShape<F>) -> BspTree<F> {
        // prune nodes into pruned_nodes and collect index change into index_mapping
        let mut pruned_nodes = Vec::new();
        let mut index_mapping = HashMap::new();

        let start_node = (0, UpdateParent::None, shape.clone());
        let mut new_index = 0;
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

        let pruned_n_nodes = self.nodes.len() - tree.nodes.len();
        dbg!(pruned_n_nodes);
        //tree.merge_suboptimal_end_nodes();
        //if prune_diff > 0 {
        //    tree = tree.pruned_by_shape(shape);
        //}

        tree
    }

    pub fn intersect(&mut self, other: BspTree<F>) {
        assert![!other.nodes.is_empty()];
        *self = self.pruned_by_shape(&self.bounding_shape);
        let leaf_shapes: Vec<_> = self.iter_inner_leafs_with_shapes().collect();
        for (index, shape) in leaf_shapes {
            let mut pruned_tree = other.clone(); //pruning here leads to wrong leaf in/outside :(((((((( TODO: FIX for perf pruned_by_shape(&shape);
            if pruned_tree.nodes.len() >= 2 {
                let base_index = self.nodes.len() - 1;
                pruned_tree.increase_root_index(base_index);
                self.nodes[index] = pruned_tree.nodes[0]; // insert the root at current leaf location
                self.nodes.extend(pruned_tree.nodes.into_iter().skip(1)); // append the remaining nodes at the end
            }
        }
        self.prune();
        self.merge_suboptimal_end_nodes();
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
    /// /// TODO: this seems to break stuff :(((
    pub fn negate(&mut self) {
        for node in self.nodes.iter_mut() {
            match node {
                Node::Leaf(is_inside) => *is_inside = !*is_inside,
                Node::Internal(internal) => {
                    //internal.plane.a = -internal.plane.a;
                    //internal.plane.b = -internal.plane.b;
                    //internal.plane.c = -internal.plane.c;
                    //(internal.front, internal.back) = (internal.back, internal.front)
                }
            };
        }
        //*self = self.pruned_by_shape(&self.bounding_shape);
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
        // TODO: !! check if translate outside of bb breaks some stuff...;
        // should we not allow it, or re-cut this tree?
        self.prune(); // TODO: rm for perf and disallow move out and disallow??
    }

    /// recursively merge nodes that contain same location leaf nodes ((in, in) or (out, out))
    pub fn merge_suboptimal_end_nodes(&mut self) {
        let mut merged_n_nodes = 0;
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
            merged_n_nodes += merge_nodes.len();
            for (node_id, is_inside) in merge_nodes {
                self.nodes[node_id] = Node::Leaf(is_inside)
            }
        }
        dbg!(merged_n_nodes);
    }

    pub fn to_poly_mesh(&self) -> PolyMesh {
        let mut polymesh = PolyMesh::new();

        let leaf_shapes_cache: HashMap<_, _> = self.iter_leafs_with_shapes().collect();

        for (is_inside, sibling_mapping, shape) in self.iter_leafs_with_sibling_mapping_and_shapes() {
            let shape_center = shape.calc_center_f64();

            for (plane_id, face_points) in shape.get_faces() {
                // only add nodes in out/in transition to mesh
                if plane_id < self.bounding_shape.n_planes() {
                    // extra checks for planes that are part of the bounding shape since they are not inserted into the sibling_mapping.
                    if is_inside {
                        // same as Node::Leaf(true), Node::Leaf(false), since outside of bounding box == false
                        polymesh.add_face(*shape.plane(plane_id), face_points, shape_center, true);
                    }
                } else {
                    let (parent_index, sibling_index) = sibling_mapping[&plane_id];
                    let sibling = self.nodes[sibling_index];
                    let parent = self.nodes[parent_index];
                    //if is_inside {
                    // all leafs in the sibling tree that contain this face must be at the other side (in->out or out->in) of the currently tested shape
                    if self
                        .iter_breadth_first(sibling_index)
                        .filter(|node_id| {
                            // filter all nodes that are leafs, contain the plane[plane_id] and intersect the currently tested face
                            leaf_shapes_cache
                                .get(&node_id)
                                .map(|shape| {
                                    shape.contains_plane_id(plane_id)
                                        && shape
                                            .get_polygon_shape_from_plane_index(plane_id)
                                            .unwrap()
                                            .polygon_collides_with_point_set(&face_points, plane_id)
                                })
                                .unwrap_or(false)
                        })
                        .all(|leaf_id| self.nodes[leaf_id].is_leaf_at_side(!is_inside))
                    {
                        polymesh.add_face(*shape.plane(plane_id), face_points, shape_center, is_inside)
                    }
                    /*
                    //} else if !is_inside {
                        // all leafs in the sibling tree that contain this face must be ---outer--- leafs
                        if self
                            .iter_breadth_first(sibling_index)
                            .filter(|node_id| {
                                leaf_shapes_cache
                                    .get(&node_id)
                                    .map(|shape| {
                                        shape.contains_plane_id(plane_id)
                                            && shape
                                                .get_polygon_shape_from_plane_index(plane_id)
                                                .unwrap()
                                                .collides_with_point_set(&face_points)
                                    })
                                    .unwrap_or(false)
                            })
                            .all(|leaf_id| self.nodes[leaf_id].is_leaf_inside())
                        {
                            polymesh.add_face(*shape.plane(plane_id), face_points, shape_center, false)
                        }
                    }*/
                    // TODO: or cut face against sibling subtree???? !!!!
                }
            }
        }
        polymesh
    }
}
