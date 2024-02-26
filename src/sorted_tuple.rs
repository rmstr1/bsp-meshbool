use std::hash::Hash;

#[derive(Copy, Clone, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub(crate) struct SortedTuple(usize, usize);

impl SortedTuple {
    pub fn new(a: usize, b: usize) -> SortedTuple {
        if a < b {
            SortedTuple(a, b)
        } else {
            SortedTuple(b, a)
        }
    }

    pub fn as_tuple(self) -> (usize, usize) {
        (self.0, self.1)
    }
}
