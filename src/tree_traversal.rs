use std::collections::VecDeque;

pub(crate) struct TreeBreadthFirstIter<TNode, FChildren> {
    deque: VecDeque<TNode>,
    children_fn: FChildren,
}

impl<TNode, FChildren> TreeBreadthFirstIter<TNode, FChildren> {
    pub fn new(start_node: TNode, children_fn: FChildren) -> Self {
        let mut deque = VecDeque::new();
        deque.push_front(start_node);
        Self { deque, children_fn }
    }
}

impl<TNode, FChildren> Iterator for TreeBreadthFirstIter<TNode, FChildren>
where
    FChildren: FnMut(&TNode) -> Vec<TNode>,
{
    type Item = TNode;

    fn next(&mut self) -> Option<Self::Item> {
        if let Some(node) = self.deque.pop_front() {
            self.deque.extend((self.children_fn)(&node).into_iter());
            Some(node)
        } else {
            None
        }
    }
}

pub(crate) struct TreeDepthFirstIter<TNode, FChildren> {
    stack: Vec<TNode>,
    children_fn: FChildren,
}

impl<TNode, FChildren> TreeDepthFirstIter<TNode, FChildren> {
    pub fn new(start_node: TNode, children_fn: FChildren) -> Self {
        let mut stack = Vec::new();
        stack.push(start_node);
        Self { stack, children_fn }
    }
}

impl<TNode, FChildren> Iterator for TreeDepthFirstIter<TNode, FChildren>
where
    FChildren: FnMut(&TNode) -> Vec<TNode>,
{
    type Item = TNode;

    fn next(&mut self) -> Option<Self::Item> {
        if let Some(node) = self.stack.pop() {
            self.stack.extend((self.children_fn)(&node).into_iter());
            Some(node)
        } else {
            None
        }
    }
}
