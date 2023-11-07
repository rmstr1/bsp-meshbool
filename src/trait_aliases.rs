use num_traits::{NumAssignRef, NumRef, Signed};
use std::fmt::Debug;
use std::marker::{Send, Sync};

pub trait OrderedField: Clone + NumRef + NumAssignRef + Signed + PartialOrd + Ord + Eq + Send + Sync + Debug {}

impl<T> OrderedField for T where T: Clone + NumRef + NumAssignRef + Signed + PartialOrd + Ord + Eq + Send + Sync + Debug {}
