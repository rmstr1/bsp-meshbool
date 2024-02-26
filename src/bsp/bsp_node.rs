use crate::primitives::Hyperplane;
use gmath::combinatorics::binomial;
use num_traits::Signed;
use std::fmt::Debug;

pub(crate) type NodeIndex = usize;

#[derive(Copy, Clone, Debug)]
pub(crate) enum BspNode<F, const DIM: usize>
where
    [(); binomial(DIM + 0 + 1, DIM)]:,
{
    Internal(Internal<F, DIM>),
    Leaf(bool), // Leaf(is_insied)
}

#[derive(Copy, Clone, Debug)]
pub(crate) struct Internal<F, const DIM: usize>
where
    [(); binomial(DIM + 0 + 1, DIM)]:,
{
    pub(crate) splitter: Hyperplane<F, DIM>,
    pub(crate) front: NodeIndex,
    pub(crate) back: NodeIndex,
}

impl<F, const DIM: usize> BspNode<F, DIM>
where
    F: Clone + Signed + Debug,
    [(); binomial(DIM + 0 + 1, DIM)]:,
{
    pub(crate) fn unwrap_internal_mut(&mut self) -> &mut Internal<F, DIM> {
        match self {
            BspNode::Internal(node) => node,
            _ => panic!(),
        }
    }

    pub(crate) fn is_internal(&self) -> bool {
        match self {
            BspNode::Internal(_) => true,
            _ => false,
        }
    }

    pub(crate) fn is_leaf(&self) -> bool {
        !self.is_internal()
    }

    pub(crate) fn is_leaf_masked(&self, is_inside: bool) -> bool {
        match self {
            BspNode::Leaf(b) if *b == is_inside => true,
            _ => false,
        }
    }

    pub(crate) fn is_leaf_inside(&self) -> bool {
        match self {
            BspNode::Leaf(true) => true,
            _ => false,
        }
    }

    pub(crate) fn is_leaf_outside(&self) -> bool {
        match self {
            BspNode::Leaf(false) => true,
            _ => false,
        }
    }
}
