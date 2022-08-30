use std::hash::Hash;

#[derive(Copy, Clone, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct SortedTuple(pub usize, pub usize);

impl SortedTuple {
    pub fn new(a: usize, b: usize) -> SortedTuple {
        if a < b {
            SortedTuple(a, b)
        } else {
            SortedTuple(b, a)
        }
    }
}
