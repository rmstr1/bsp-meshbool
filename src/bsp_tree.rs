use crate::point3::Point3;
use std::collections::HashMap;

type BspIndex = u64;

pub enum BspChild {
    Outsite,
    Inside,
    Child(BspIndex),
}

pub struct BspNode {
    a: Point3,
    b: Point3,
    c: Point3,
    child: BspChild,
}

pub struct BspTree {
    nodes: HashMap<BspIndex, BspNode>,
}
