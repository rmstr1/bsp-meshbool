use crate::convex_shape::{ConvexShape, PlaneIndex, SplitResult};
use crate::indexed_tree_traversal::Tree;
use crate::plane::Plane;
use crate::polymesh::PolyMesh;
use num_traits::{AsPrimitive, PrimInt, Signed};
use std::collections::HashMap;

type BspIndex = usize;

#[derive(Copy, Clone, Debug)]
pub enum Node<F>
where
    F: PrimInt + Signed + AsPrimitive<f64> + core::fmt::Debug,
{
    Internal(Internal<F>),
    Leaf(bool),
}

#[derive(Copy, Clone, Debug)]
pub struct Internal<F>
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
    pub fn unwrap_internal_mut(&mut self) -> &mut Internal<F> {
        match self {
            Node::Internal(node) => node,
            _ => panic!(),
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

/*impl<F> Tree<BspIndex> for BspTree<F>
where
    F: PrimInt + Signed + AsPrimitive<f64> + core::fmt::Debug,
{
    fn children(&self, index: &BspIndex) -> Vec<BspIndex> {
        match self.nodes[*index] {
            Node::Internal(internal) => vec![internal.front, internal.back],
            Node::Leaf(_) => vec![],
        }
    }
}*/

impl<F> Tree<(BspIndex, ConvexShape<F>)> for BspTree<F>
where
    F: PrimInt + Signed + AsPrimitive<f64> + core::fmt::Debug,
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

/// iter with sibling_mapping for each shape, which maps the plane id of the shape to ist sibling node in the bsp tree
impl<F> Tree<(BspIndex, HashMap<PlaneIndex, BspIndex>, ConvexShape<F>)> for BspTree<F>
where
    F: PrimInt + Signed + AsPrimitive<f64> + core::fmt::Debug,
{
    fn children(
        &self,
        node: &(BspIndex, HashMap<PlaneIndex, BspIndex>, ConvexShape<F>),
    ) -> Vec<(BspIndex, HashMap<PlaneIndex, BspIndex>, ConvexShape<F>)> {
        let (node_id, sibling_mapping, shape) = node;
        match self.nodes[*node_id] {
            Node::Internal(internal) => match shape.split(internal.plane) {
                SplitResult::Front(sr) => self.children(&(internal.front, sibling_mapping.clone(), sr)), // recursively skip non-cutting nodes
                SplitResult::Back(sr) => self.children(&(internal.back, sibling_mapping.clone(), sr)), // recursively skip non-cutting nodes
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
    Front(BspIndex),
    Back(BspIndex),
    SingleLeafFront(BspIndex),
    SingleLeafBack(BspIndex),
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
                    SplitResult::Front(shape) => {
                        if let Node::Leaf(_) = tree.nodes[internal.front] {
                            // no cut starting from the parentid node has hit the shape -> therefore change the parent_id node to a leaf.
                            vec![(internal.front, UpdateParent::SingleLeafFront(parent_id), shape)]
                        } else {
                            // skip and keep parent_id
                            _children(tree, internal.front, parent_id, &shape)
                        }
                    }
                    SplitResult::Back(shape) => {
                        if let Node::Leaf(_) = tree.nodes[internal.back] {
                            // no cut starting from the parentid node has hit the shape -> therefore change the parent_id node to a leaf.
                            vec![(internal.back, UpdateParent::SingleLeafBack(parent_id), shape)]
                        } else {
                            // skip and keep parent_id
                            _children(tree, internal.back, parent_id, &shape)
                        }
                    }
                    SplitResult::Split(front_shape, back_shape) => vec![
                        (internal.front, UpdateParent::Front(parent_id), front_shape),
                        (internal.back, UpdateParent::Back(parent_id), back_shape),
                    ],
                },
                Node::Leaf(_) => vec![],
            }
        }
        _children(self, node.0, node.0, &node.2)
    }
}

impl<F> BspTree<F>
where
    F: PrimInt + Signed + AsPrimitive<f64> + core::fmt::Debug,
{
    pub fn new(r_bounding_box: F) -> BspTree<F> {
        BspTree {
            bounding_shape: ConvexShape::new(r_bounding_box, -r_bounding_box),
            nodes: vec![Node::Leaf(true)],
        }
    }

    pub fn size(&self) -> usize {
        self.nodes.len()
    }

    pub fn iter_inner_leafs_with_shapes(&self) -> impl Iterator<Item = (BspIndex, ConvexShape<F>)> + '_ {
        let start_node = (0, self.bounding_shape.clone());
        self.iter_breadth_first(start_node).filter(|(index, _shape)| {
            if let Node::Leaf(is_inside) = self.nodes[*index] {
                is_inside
            } else {
                false
            }
        })
    }

    pub fn iter_leafs_with_sibling_mapping_and_shapes(
        &self,
    ) -> impl Iterator<Item = (BspIndex, HashMap<PlaneIndex, BspIndex>, ConvexShape<F>)> + '_ {
        let start_node = (0, HashMap::new(), self.bounding_shape.clone());
        self.iter_breadth_first(start_node)
            .filter(|(index, _sibling_mapping, _shape)| {
                if let Node::Leaf(_) = self.nodes[*index] {
                    true
                } else {
                    false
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

    /// prunes all planes not intersecting shape
    fn pruned_by_shape(&self, shape: &ConvexShape<F>) -> BspTree<F> {
        // prune nodes into pruned_nodes and collect index change into index_mapping
        let mut pruned_nodes = Vec::new();
        let mut index_mapping = HashMap::new();

        let start_node = (0, UpdateParent::None, shape.clone());
        for (new_index, (old_index, update_parent, _shape)) in self.iter_breadth_first(start_node).enumerate() {
            match update_parent {
                UpdateParent::SingleLeafFront(parent_id) => pruned_nodes[index_mapping[&parent_id]] = Node::Leaf(false), // TODO: is is_inside true / false correct???
                UpdateParent::SingleLeafBack(parent_id) => pruned_nodes[index_mapping[&parent_id]] = Node::Leaf(true), // TODO: is is_inside true / false correct???
                UpdateParent::Front(parent_id) => {
                    pruned_nodes.push(self.nodes[old_index]);
                    index_mapping.insert(old_index, new_index);
                    pruned_nodes[index_mapping[&parent_id]].unwrap_internal_mut().front = new_index
                }
                UpdateParent::Back(parent_id) => {
                    pruned_nodes.push(self.nodes[old_index]);
                    index_mapping.insert(old_index, new_index);
                    pruned_nodes[index_mapping[&parent_id]].unwrap_internal_mut().back = new_index
                }
                UpdateParent::None => {
                    pruned_nodes.push(self.nodes[old_index]);
                    index_mapping.insert(old_index, new_index);
                }
            }
        }

        BspTree {
            nodes: pruned_nodes,
            bounding_shape: shape.clone(),
        }
    }

    pub fn intersect(&mut self, other: BspTree<F>) {
        assert![!other.nodes.is_empty()];

        let leaf_shapes: Vec<_> = self.iter_inner_leafs_with_shapes().collect();

        for (index, shape) in leaf_shapes {
            //let mut pruned_tree = other.clone();
            let mut pruned_tree = other.pruned_by_shape(&shape);
            if pruned_tree.nodes.len() >= 2 {
                let base_index = self.nodes.len() - 1;
                pruned_tree.increase_root_index(base_index);
                self.nodes[index] = pruned_tree.nodes[0]; // insert the root at current leaf location
                self.nodes.extend(pruned_tree.nodes.into_iter().skip(1)); // append the remaining nodes at the end
            }
        }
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

    pub fn to_poly_mesh_old(&self) -> PolyMesh {
        let mut polymesh = PolyMesh::new();
        for (_node_id, shape) in self.iter_inner_leafs_with_shapes() {
            // TODO:: add only inner-outer-transition faces
            polymesh.add_shape_old(&shape);
        }
        polymesh
    }

    pub fn merge_suboptimal_nodes(&mut self) {
        println!("mergeing suboptimal nodes~~~");
        let mut merged_n_nodes = 0;
        loop {
            let merge_nodes: Vec<_> = self
                .nodes
                .iter()
                .enumerate()
                .filter_map(|(node_id, node)| match node {
                    Node::Internal(internal) => match (self.nodes[internal.front], self.nodes[internal.back]) {
                        (Node::Leaf(true), Node::Leaf(true)) => Some((node_id, true)),
                        (Node::Leaf(false), Node::Leaf(false)) => Some((node_id, true)),
                        _ => None,
                    },
                    Node::Leaf(_) => None,
                })
                .collect();

            if merge_nodes.len() == 0 {
                break;
            }

            merged_n_nodes += merge_nodes.len();
            for (node_id, is_inside) in merge_nodes {
                self.nodes[node_id] = Node::Leaf(is_inside)
            }
        }
        dbg!(merged_n_nodes);
    }

    pub fn to_poly_mesh(&self) -> PolyMesh {
        let mut polymesh = PolyMesh::new();
        for (node_id, sibling_mapping, shape) in self.iter_leafs_with_sibling_mapping_and_shapes() {
            let shape_center = shape.calc_center_f64();

            let this_node = self.nodes[node_id];

            for (plane_id, points) in shape.get_faces() {
                // only add nodes in out/in transition to mesh
                if plane_id < self.bounding_shape.n_planes() {
                    // extra checks for planes that are part of the bounding shape since they are not inserted into the sibling_mapping.
                    if let Node::Leaf(true) = this_node {
                        // same as Node::Leaf(true), Node::Leaf(false), since outside of bounding box == false
                        polymesh.add_face(*shape.plane(plane_id), points, shape_center, true);
                    }
                } else {
                    match (this_node, self.nodes[sibling_mapping[&plane_id]]) {
                        (Node::Leaf(true), Node::Leaf(false)) => {
                            polymesh.add_face(*shape.plane(plane_id), points, shape_center, true)
                        }
                        (Node::Leaf(false), Node::Leaf(true)) => {
                            polymesh.add_face(*shape.plane(plane_id), points, shape_center, false)
                        }
                        _ => (),
                    }
                }
            }
        }
        polymesh
    }
}
