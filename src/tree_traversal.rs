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
        match self.stack.pop() {
            Some(node) => {
                self.stack.extend((self.children_fn)(&node).into_iter());
                Some(node)
            }
            _ => None,
        }
    }
}
