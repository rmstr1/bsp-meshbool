use num_traits::{NumAssignRef, NumRef, One, Signed, Zero};
use std::fmt::Debug;

pub trait OrderedField: Clone + NumRef + NumAssignRef + Signed + Zero + One + PartialOrd + Ord + Eq + Debug {}

impl<T> OrderedField for T where T: Clone + NumRef + NumAssignRef + Signed + Zero + One + PartialOrd + Ord + Eq + Debug {}
