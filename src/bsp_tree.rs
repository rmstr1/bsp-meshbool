use crate::point3::Point3;
use std::collections::HashMap;

type BspIndex = u64;

#[derive(Copy, Clone, Debug)]
pub struct BspNode {
    a: Point3,
    b: Point3,
    c: Point3,
    positive: Option<BspIndex>, // half space in direction of plane normal
    negative: Option<BspIndex>, // half space in direction opposite to plane normal
}

#[derive(Clone, Debug)]
pub struct BspTree {
    node_counter: u64,
    nodes: HashMap<BspIndex, BspNode>,
}

impl BspTree {
    pub fn new() -> BspTree {
        BspTree {
            node_counter: 0,
            nodes: HashMap::new(),
        }
    }

    /// For all nodes, permutate the order the plane points so by the right hand rule the plane normal points in the opposite direction
    pub fn negate(&mut self) {
        for node in self.nodes.values_mut() {
            (node.b, node.c) = (node.c, node.b);
            (node.positive, node.negative) = (node.negative, node.positive);
        }
    }

    /// For all nodes, permutate the order the plane points so by the right hand rule the plane normal points in the opposite direction
    pub fn translate(&mut self, translate_by: Point3) {
        for node in self.nodes.values_mut() {
            node.a += translate_by;
            node.b += translate_by;
            node.c += translate_by;
        }
    }

    //pub fn rotate(&mut self) {
    // TODO: rotate by shearing ??? or discretize after rotation;
    // needs cleanup after rotation
    // https://www.ocf.berkeley.edu/~fricke/projects/israel/paeth/rotation_by_shearing.html
    //}
}
