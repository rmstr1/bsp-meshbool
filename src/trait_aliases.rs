use num_traits::{NumAssignRef, NumRef, Signed};
use std::fmt::Debug;

pub trait OrderedField: Clone + NumRef + NumAssignRef + Signed + PartialOrd + Ord + Eq + Debug {}

impl<T> OrderedField for T where T: Clone + NumRef + NumAssignRef + Signed + PartialOrd + Ord + Eq + Debug {}
