use crate::primitives_3d::Plane3D;
use num_traits::Signed;
use std::fmt::Debug;

pub type NodeIndex = usize;

#[derive(Copy, Clone, Debug)]
pub(crate) enum Node<F> {
    Internal(Internal<F>),
    Leaf(bool), // Leaf(is_insied)
}

#[derive(Copy, Clone, Debug)]
pub(crate) struct Internal<F> {
    pub(crate) splitter: Plane3D<F>,
    pub(crate) front: NodeIndex,
    pub(crate) back: NodeIndex,
}

impl<F> Node<F>
where
    F: Clone + Signed + Debug,
{
    pub(crate) fn unwrap_internal_mut(&mut self) -> &mut Internal<F> {
        match self {
            Node::Internal(node) => node,
            _ => panic!(),
        }
    }

    pub(crate) fn is_internal(&self) -> bool {
        match self {
            Node::Internal(_) => true,
            _ => false,
        }
    }

    pub(crate) fn is_leaf(&self) -> bool {
        !self.is_internal()
    }

    pub(crate) fn is_leaf_outside(&self) -> bool {
        match self {
            Node::Leaf(false) => true,
            _ => false,
        }
    }

    pub(crate) fn is_leaf_inside(&self) -> bool {
        match self {
            Node::Leaf(true) => true,
            _ => false,
        }
    }
}
