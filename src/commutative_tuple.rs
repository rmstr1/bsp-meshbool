use std::cmp::Ordering;
use std::hash::{Hash, Hasher};

/// Index tuple that is commutative with respect to Eq, Ord, Hash traits
#[derive(Copy, Clone, Debug)]
pub struct CommutativeTuple(pub usize, pub usize);

impl CommutativeTuple {
    #[inline(always)]
    fn as_ascending_tuple(&self) -> (usize, usize) {
        // TODO: sse2?
        if self.0 < self.1 {
            (self.0, self.1)
        } else {
            (self.1, self.0)
        }
    }
}

impl PartialEq for CommutativeTuple {
    fn eq(&self, other: &Self) -> bool {
        (self.0 == other.0 && self.1 == other.1) || (self.0 == other.1 && self.1 == other.0)
    }
}

impl Eq for CommutativeTuple {}

impl Ord for CommutativeTuple {
    fn cmp(&self, other: &Self) -> Ordering {
        (self.as_ascending_tuple()).cmp(&(other.as_ascending_tuple()))
    }
}

impl PartialOrd for CommutativeTuple {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Hash for CommutativeTuple {
    fn hash<H: Hasher>(&self, state: &mut H) {
        self.as_ascending_tuple().hash(state);
    }
}

/// triple that is commutative with respect to Eq, Ord, Hash traits, i.e. abc == bac == acb == ...
/// could be used as a index into triangle struct
#[derive(Copy, Clone, Debug)]
pub struct CommutativeTriple(pub usize, pub usize, pub usize);

impl CommutativeTriple {
    #[inline(always)]
    fn as_ascending_tuple(&self) -> (usize, usize, usize) {
        // TODO: simd sort
        let (mut a, mut b, mut c) = (self.0, self.1, self.2);
        if a > b {
            (a, b) = (b, a);
        }
        if a > c {
            (a, c) = (c, a);
        }
        if b > c {
            (b, c) = (c, b);
        }
        (a, b, c)
    }
}

impl PartialEq for CommutativeTriple {
    fn eq(&self, other: &Self) -> bool {
        self.as_ascending_tuple() == other.as_ascending_tuple()
    }
}

impl Eq for CommutativeTriple {}

impl Ord for CommutativeTriple {
    fn cmp(&self, other: &Self) -> Ordering {
        (self.as_ascending_tuple()).cmp(&(other.as_ascending_tuple()))
    }
}

impl PartialOrd for CommutativeTriple {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Hash for CommutativeTriple {
    fn hash<H: Hasher>(&self, state: &mut H) {
        self.as_ascending_tuple().hash(state);
    }
}
