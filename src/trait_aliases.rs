use num_traits::{NumAssignRef, NumRef, Signed};
use std::fmt::Debug;
use std::marker::{Send, Sync};

pub trait Field: Clone + NumRef + NumAssignRef + Signed + Send + Sync + Debug {}

impl<T> Field for T where T: Clone + NumRef + NumAssignRef + Signed + Send + Sync + Debug {}

pub trait OrderedField: Field + PartialOrd + Ord + Eq {}

impl<T> OrderedField for T where T: Field + PartialOrd + Ord + Eq {}
