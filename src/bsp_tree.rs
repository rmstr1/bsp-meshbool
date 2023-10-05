use crate::convex_shape::{ConvexShape, PlaneIndex, SplitResult};
use crate::plane::Plane;
use crate::point::Point;
use crate::tree_traversal::TreeDepthFirstIter;
use num_traits::{NumAssignRef, NumRef, One, Signed, Zero};
use std::collections::{BTreeSet, HashMap};
use std::fmt::Debug;

pub type NodeIndex = usize;

#[derive(Copy, Clone, Debug)]
pub enum Node<F> {
    Internal(Internal<F>),
    Leaf(bool), // Leaf(is_insied)
}

#[derive(Copy, Clone, Debug)]
pub struct Internal<F> {
    plane: Plane<F>,
    front: NodeIndex,
    back: NodeIndex,
}

impl<F> Node<F>
where
    F: Clone + Signed + Debug,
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

pub struct BoundaryPolygon<F> {
    pub plane: Plane<F>,
    pub points: BTreeSet<Point<F>>,
}

impl<F> BspTree<F>
where
    F: Clone + NumRef + NumAssignRef + Signed + Zero + One + PartialOrd + Ord + Eq + Debug,
{
    pub fn new(r_bounding_box: F) -> BspTree<F> {
        BspTree {
            bounding_shape: ConvexShape::bounding_box(r_bounding_box),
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

    // ===== iterators =====

    /// iter subtree at index
    pub fn iter_subtree(&self, index: NodeIndex) -> impl Iterator<Item = NodeIndex> + '_ {
        TreeDepthFirstIter::new(index, |node: &usize| match &self.nodes[*node] {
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
        self.iter_subtree(index)
            .filter(|node_id| self.nodes[*node_id].is_leaf_inside())
    }

    /// iter subtree leafs at index
    pub fn iter_subtree_outer_leafs(&self, index: NodeIndex) -> impl Iterator<Item = NodeIndex> + '_ {
        self.iter_subtree(index)
            .filter(|node_id| self.nodes[*node_id].is_leaf_outside())
    }

    /// accumulate shapes and iterate over leaf nodes with shapes
    pub fn iter_shapes(&self) -> impl Iterator<Item = (NodeIndex, ConvexShape<F>)> + '_ {
        let start_node = (0, self.bounding_shape.clone());
        TreeDepthFirstIter::new(start_node, |node: &(NodeIndex, ConvexShape<F>)| {
            let (node_id, shape) = node;
            match &self.nodes[*node_id] {
                Node::Internal(internal) => match shape.split(internal.plane.clone(), true) {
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
        self.iter_shapes()
            .filter(|(node_id, _shape)| self.nodes[*node_id].is_leaf_inside())
    }

    /// accumulate shapes and iterate over inner leaf nodes with shapes
    pub fn iter_outer_leafs_with_shapes(&self) -> impl Iterator<Item = (NodeIndex, ConvexShape<F>)> + '_ {
        self.iter_shapes()
            .filter(|(node_id, _shape)| self.nodes[*node_id].is_leaf_outside())
    }

    /// iter with sibling_mapping for each shape, which maps the plane id of the shape to ist sibling node in the bsp tree
    /// NOTE: expects non-splitting planes to be pruned before this function is called
    pub fn iter_shapes_with_sibling_mapping(
        &self,
    ) -> impl Iterator<Item = (NodeIndex, ConvexShape<F>, SiblingMapping)> + '_ {
        let start_node = (0, self.bounding_shape.clone(), HashMap::new());
        TreeDepthFirstIter::new(start_node, |node: &(NodeIndex, ConvexShape<F>, SiblingMapping)| {
            let (node_id, shape, sibling_mapping) = node;
            match &self.nodes[*node_id] {
                Node::Internal(internal) => match shape.split(internal.plane.clone(), true) {
                    // SplitResult::Front/Back should generally not be reached because non-splitting planes should have been pruned before calling this function.
                    SplitResult::Front(front) => {
                        vec![(internal.front, front, sibling_mapping.clone())]
                    }
                    SplitResult::Back(back) => {
                        vec![(internal.back, back, sibling_mapping.clone())]
                    }
                    SplitResult::Split(front, back) => {
                        let plane_id = shape.last_cutting_plane_index();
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
                Node::Leaf(_) => vec![],
            }
        })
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
                F: Clone + NumRef + NumAssignRef + Signed + PartialOrd + Ord + Eq + Debug,
            {
                match &tree.nodes[check_node_id] {
                    Node::Internal(internal) => match shape.split(internal.plane.clone(), true) {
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

    // ===== boolean helper methods =====

    /// recursively merge nodes that contain same location leaf nodes ((in, in) or (out, out))
    fn merge_suboptimal_leafs(&mut self) {
        loop {
            let merge_nodes: Vec<_> = self
                .nodes
                .iter()
                .enumerate()
                .filter_map(|(node_id, node)| match node {
                    Node::Internal(internal) => match (&self.nodes[internal.front], &self.nodes[internal.back]) {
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
                Node::Leaf(_) => (),
                Node::Internal(node) => {
                    node.front += root_index;
                    node.back += root_index;
                }
            };
        }
    }

    // ===== boolean ops =====

    /// computes the intersection of self with other
    /// at each INNER leaf shape of self, add the bsp tree of other, intersected with the leaf shape.
    pub fn intersect(&mut self, other: BspTree<F>) {
        assert![!other.nodes.is_empty()];
        let inner_leafs: Vec<_> = self.iter_inner_leafs_with_shapes().collect(); // TODO: cached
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

    /// computes the union of self with other
    /// at each OUTER leaf shape of self, add the bsp tree of other, intersected with the leaf shape.
    pub fn union(&mut self, other: BspTree<F>) {
        assert![!other.nodes.is_empty()];
        let outer_leafs: Vec<_> = self.iter_outer_leafs_with_shapes().collect(); // TODO: cached
        for (leaf_id, leaf_shape) in outer_leafs {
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

    /// negates is_inside for all leafs
    pub fn negate(&mut self) {
        for node in self.nodes.iter_mut() {
            match node {
                Node::Leaf(is_inside) => *is_inside = !*is_inside,
                Node::Internal(_) => {}
            };
        }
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

    /// used to construct bsp tree from polygonal faces.
    /// Fast Exact Booleans for Iterated CSG using Octree-Embedded BSPs
    /// Section 3.6
    /// TODO: plane-based polygons / ConvexShape instead of plane-line intersection to construct points, otherwise point coordinates might get too large?
    pub fn insert_polygon(&mut self, points: &[Point<F>], plane: Plane<F>) {
        let mut traversal = vec![(0, Vec::from(points))];

        while let Some((node_id, points)) = traversal.pop() {
            match &self.nodes[node_id] {
                Node::Internal(internal) => {
                    let mut front_points = Vec::new();
                    let mut back_points = Vec::new();
                    let mut n_contact_points = 0;

                    let mut last_point = points.iter().last().unwrap().clone();
                    let mut last_classify = last_point.classify(&internal.plane);
                    for point in points {
                        let classify = point.classify(&internal.plane);

                        if last_classify != F::zero() && classify != F::zero() && last_classify != classify {
                            // edge is split by plane
                            // => calculate split point and add it to front and back plane, in the correct position.

                            let new_point = last_point.wedge(&point).meet_plane(&internal.plane); // TODO: test meet_plane fn

                            if classify > F::zero() {
                                back_points.push(new_point.clone());

                                front_points.push(new_point);
                                front_points.push(point.clone());
                            } else {
                                front_points.push(new_point.clone());

                                back_points.push(new_point);
                                back_points.push(point.clone());
                            }
                        } else {
                            // edge is on one side of plane, or one one of the edge points is a contact point.
                            if classify > F::zero() {
                                front_points.push(point.clone());
                            } else if classify < F::zero() {
                                back_points.push(point.clone());
                            } else {
                                front_points.push(point.clone());
                                back_points.push(point.clone());
                                n_contact_points += 1;
                            }
                        }

                        last_point = point;
                        last_classify = classify;
                    }

                    // front_points.len() != n_contact_points to ignore same-plane cut
                    if !front_points.is_empty() && front_points.len() != n_contact_points {
                        traversal.push((internal.front, front_points));
                    }

                    if !back_points.is_empty() && back_points.len() != n_contact_points {
                        traversal.push((internal.back, back_points));
                    }
                }
                Node::Leaf(_) => {
                    let front_id = self.nodes.len();
                    let back_id = front_id + 1;
                    self.nodes.push(Node::Leaf(false)); // front leaf is outside by convention
                    self.nodes.push(Node::Leaf(true)); // back leaf is inside by convention
                    self.nodes[node_id] = Node::Internal(Internal {
                        plane: plane.clone(),
                        front: front_id,
                        back: back_id,
                    })
                }
            }
        }
    }

    // ===== edit ops =====

    pub fn translate(&mut self, x: F, y: F, z: F) {
        for node in self.nodes.iter_mut() {
            match node {
                Node::Internal(node) => node.plane.translate(x.clone(), y.clone(), z.clone()),
                Node::Leaf(_) => (),
            }
        }
    }

    pub fn mirror_x(&mut self) {
        for node in self.nodes.iter_mut() {
            match node {
                Node::Internal(node) => node.plane.mirror_x(),
                Node::Leaf(_) => (),
            }
        }
    }

    pub fn mirror_y(&mut self) {
        for node in self.nodes.iter_mut() {
            match node {
                Node::Internal(node) => node.plane.mirror_y(),
                Node::Leaf(_) => (),
            }
        }
    }

    pub fn mirror_z(&mut self) {
        for node in self.nodes.iter_mut() {
            match node {
                Node::Internal(node) => node.plane.mirror_z(),
                Node::Leaf(_) => (),
            }
        }
    }

    pub fn rotate_x_onto_y(&mut self) {
        for node in self.nodes.iter_mut() {
            match node {
                Node::Internal(node) => {
                    node.plane.swap_x_y();
                    node.plane.mirror_x()
                }
                Node::Leaf(_) => (),
            }
        }
    }

    pub fn rotate_y_onto_z(&mut self) {
        for node in self.nodes.iter_mut() {
            match node {
                Node::Internal(node) => {
                    node.plane.swap_y_z();
                    node.plane.mirror_y()
                }
                Node::Leaf(_) => (),
            }
        }
    }

    pub fn rotate_z_onto_x(&mut self) {
        for node in self.nodes.iter_mut() {
            match node {
                Node::Internal(node) => {
                    node.plane.swap_x_z();
                    node.plane.mirror_z()
                }
                Node::Leaf(_) => (),
            }
        }
    }

    // TODO: scale, shear, twist, screw, sweep, extrude, shrink etc

    // ===== boundary extraction =====

    /// extract the boundary; cut polygons in a way that they form a manifoly mesh (no T-shaped connectsions that would introduce holes in halfedge mesh);
    pub fn boundary_polygons(&self) -> Vec<BoundaryPolygon<F>> {
        let leaf_shapes_cache: HashMap<_, _> = self.iter_leafs_with_shapes().collect();
        let mut boundary_polygons = Vec::<BoundaryPolygon<F>>::new();

        // collect all  polygons
        for (_node_id, shape, sibling_mapping) in self
            .iter_shapes_with_sibling_mapping()
            .filter(|(node_id, _shape, _sibling_mapping)| self.nodes[*node_id].is_leaf_inside())
        {
            for (plane_id, face_polygon) in shape.iter_face_polygons() {
                let plane = shape.plane(plane_id).clone();
                let outwards_facing_plane = if shape.plane_normal_facing_out(&plane) {
                    plane.clone()
                } else {
                    plane.clone().inverse()
                };

                if plane_id < self.bounding_shape().n_planes() {
                    // extra checks for planes that are part of the bounding shape since they are not inserted into the sibling_mapping.
                    boundary_polygons.push(BoundaryPolygon {
                        plane: outwards_facing_plane,
                        points: BTreeSet::from_iter(face_polygon.points()),
                    });
                } else {
                    let other_plane_ids: Vec<_> = face_polygon
                        .plane_ids()
                        .filter(|id| **id != plane_id)
                        .copied()
                        .collect();

                    let sibling_id = sibling_mapping[&plane_id];

                    let (sibling_inner_leaf_shapes, sibling_outer_leaf_shapes): (Vec<_>, Vec<_>) = self
                        .iter_subtree_leafs(sibling_id)
                        .filter_map(|index| {
                            let shape = leaf_shapes_cache.get(&index)?;
                            if shape.contains_plane_id(plane_id) {
                                Some((index, shape))
                            } else {
                                None
                            }
                        })
                        .partition(|(index, _shape)| self.nodes[*index].is_leaf_inside());

                    // cut polygons against outer sibling shapes.
                    for (sibling_outer_leaf_id, sibling_outer_leaf_shape) in sibling_outer_leaf_shapes.iter() {
                        if let Some(cut_face) =
                            face_polygon.intersect_shapes_on_plane(&sibling_outer_leaf_shape, plane_id)
                        {
                            if let Some(&(_, point_planes)) = cut_face.point_entries().first() {
                                let mut points = BTreeSet::from_iter(cut_face.points());

                                // Test both point planes that are not the polygon normal plane against all other points;
                                // if one of the plane contains all other points, the face is degenerate.
                                let colinear = point_planes
                                    .into_iter()
                                    .filter(|test_plane_id| *test_plane_id != plane_id)
                                    .any(|test_plane_id| {
                                        let test_plane = cut_face.plane(test_plane_id);
                                        points.iter().all(|point| point.classify(test_plane) == F::zero())
                                    });

                                // ignore degenerate (colinear) faces
                                // cut against other leaf shape and append resulting points to remove t-shaped connections and generate a manifold mesh.
                                if !colinear {
                                    for (_id, reprune_shape) in sibling_outer_leaf_shapes
                                        .iter()
                                        .filter(|(id, _)| id != sibling_outer_leaf_id)
                                        .chain(sibling_inner_leaf_shapes.iter())
                                    {
                                        if let Some(cut_cut_face) =
                                            cut_face.intersect_shapes_on_plane(&reprune_shape, plane_id)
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
                                            cut_face.intersect_shapes_on_plane(&reprune_shape, other_plane_id)
                                        {
                                            points.extend(cut_cut_face.points());
                                        }
                                    }

                                    boundary_polygons.push(BoundaryPolygon {
                                        plane: outwards_facing_plane.clone(),
                                        points,
                                    });
                                }
                            }
                        }
                    }
                }
            }
        }

        boundary_polygons
    }

    /// extract the boundary polygons without cutting polygons against other sibling nodes, so that the resulting polygon mesh may have t-connections
    /// used for bsp simplifiyation by reconstruction.
    pub fn boundary_polygons_non_manifold(&self) -> Vec<BoundaryPolygon<F>> {
        let leaf_shapes_cache: HashMap<_, _> = self.iter_leafs_with_shapes().collect();
        let mut boundary_polygons = Vec::<BoundaryPolygon<F>>::new();

        // collect all  polygons
        for (_node_id, shape, sibling_mapping) in self
            .iter_shapes_with_sibling_mapping()
            .filter(|(node_id, _shape, _sibling_mapping)| self.nodes[*node_id].is_leaf_inside())
        {
            for (plane_id, face_polygon) in shape.iter_face_polygons() {
                let plane = shape.plane(plane_id).clone();
                let outwards_facing_plane = if shape.plane_normal_facing_out(&plane) {
                    plane.clone()
                } else {
                    plane.clone().inverse()
                };

                if plane_id < self.bounding_shape().n_planes() {
                    // extra checks for planes that are part of the bounding shape since they are not inserted into the sibling_mapping.
                    boundary_polygons.push(BoundaryPolygon {
                        plane: outwards_facing_plane,
                        points: BTreeSet::from_iter(face_polygon.points()),
                    });
                } else {
                    let sibling_id = sibling_mapping[&plane_id];

                    let sibling_outer_leaf_shapes: Vec<_> = self
                        .iter_subtree_outer_leafs(sibling_id)
                        .filter_map(|index| {
                            let shape = leaf_shapes_cache.get(&index)?;
                            if shape.contains_plane_id(plane_id) {
                                Some(shape)
                            } else {
                                None
                            }
                        })
                        .collect();

                    // cut polygons against outer sibling shapes.
                    for sibling_outer_leaf_shape in sibling_outer_leaf_shapes.iter() {
                        if let Some(cut_face) =
                            face_polygon.intersect_shapes_on_plane(sibling_outer_leaf_shape, plane_id)
                        {
                            if let Some(&(_, point_planes)) = cut_face.point_entries().first() {
                                let points = BTreeSet::from_iter(cut_face.points());

                                // Test both point planes that are not the polygon normal plane against all other points;
                                // if one of the plane contains all other points, the face is degenerate.
                                let colinear = point_planes
                                    .into_iter()
                                    .filter(|test_plane_id| *test_plane_id != plane_id)
                                    .any(|test_plane_id| {
                                        let test_plane = cut_face.plane(test_plane_id);
                                        points.iter().all(|point| point.classify(test_plane) == F::zero())
                                    });

                                // ignore degenerate (colinear) faces
                                if !colinear {
                                    boundary_polygons.push(BoundaryPolygon {
                                        plane: outwards_facing_plane.clone(),
                                        points,
                                    });
                                }
                            }
                        }
                    }
                }
            }
        }

        boundary_polygons
    }
}
