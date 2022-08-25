use crate::point3::Point3;

type BspIndex = usize;

#[derive(Copy, Clone, Debug)]
pub enum Node {
    Internal(Internal),
    Leaf(bool),
}

#[derive(Copy, Clone, Debug)]
pub struct Internal {
    a: Point3,
    b: Point3,
    c: Point3,
    front: BspIndex,
    back: BspIndex,
}

#[derive(Clone, Debug)]
pub struct BspTree {
    nodes: Vec<Node>,
}

impl BspTree {
    pub fn new() -> BspTree {
        BspTree {
            nodes: vec![Node::Leaf(true)],
        }
    }

    pub fn size(&self) -> usize {
        self.nodes.len()
    }

    pub fn get_inside_leaf_node_indices(&mut self) -> Vec<BspIndex> {
        self.nodes
            .iter()
            .enumerate()
            .filter_map(|(index, node)| match node {
                Node::Leaf(is_inside) if *is_inside => Some(index),
                _ => None,
            })
            .collect()
    }

    pub fn intersect(&mut self, other: BspTree) {
        // TODO: only insert is inside region in the first place; OR: prune after intersection or add an interior intersection and prune after full
        // nTODO: https://www.researchgate.net/profile/Ching-Kuang-Shene/publication/222424106_Improved_Binary_Space_Partition_merging/links/59fa7d5b458515d20c7d505a/Improved-Binary-Space-Partition-merging.pdf?origin=publication_detail
        assert![!other.nodes.is_empty()];
        fn increase_root_index(bsp_tree: &mut BspTree, root_index: usize) {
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

        for index in self.get_inside_leaf_node_indices().into_iter() {
            let mut insert_tree = other.clone();
            increase_root_index(&mut insert_tree, self.nodes.len() - 1);
            self.nodes[index] = insert_tree.nodes[0]; // insert the root at current leaf location
            self.nodes.extend(insert_tree.nodes.into_iter().skip(1)); // append the remaining nodes at the end
        }
    }

    pub fn cut(&mut self, a: Point3, b: Point3, c: Point3) {
        let split_plane_tree = BspTree {
            nodes: vec![
                Node::Internal(Internal {
                    a,
                    b,
                    c,
                    front: 1,
                    back: 2,
                }),
                Node::Leaf(true),
                Node::Leaf(false),
            ],
        };
        self.intersect(split_plane_tree);
    }

    /// !(!self & !other)
    pub fn union(&mut self, mut other: BspTree) {
        self.negate();
        other.negate();
        self.intersect(other);
        self.negate();
    }

    /// self & !other
    pub fn subtract(&mut self, mut other: BspTree) {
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

    pub fn translate(&mut self, translate_by: Point3) {
        for node in self.nodes.iter_mut() {
            match node {
                Node::Leaf(_) => (),
                Node::Internal(node) => {
                    node.a += translate_by;
                    node.b += translate_by;
                    node.c += translate_by;
                }
            };
        }
    }

    //pub fn rotate(&mut self) {
    // TODO: rotate by shearing ??? or discretize after rotation;
    // needs cleanup after rotation
    // https://www.ocf.berkeley.edu/~fricke/projects/israel/paeth/rotation_by_shearing.html
    //}
}
