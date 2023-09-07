use std::collections::VecDeque;

pub trait Tree<TNode>
where
    Self: Sized,
{
    fn children(&self, node: &TNode) -> Vec<TNode>;

    fn iter_breadth_first(&self, start_node: TNode) -> TreeBreadthFirstIter<'_, Self, TNode> {
        TreeBreadthFirstIter::new(self, start_node)
    }

    fn iter_depth_first(&self, start_node: TNode) -> TreeDepthFirstIter<'_, Self, TNode> {
        TreeDepthFirstIter::new(self, start_node)
    }
}

pub struct TreeBreadthFirstIter<'a, TGraph, TNode>
where
    TGraph: Tree<TNode>,
{
    tree: &'a TGraph,
    deque: VecDeque<TNode>,
}

impl<'a, TGraph, TNode> TreeBreadthFirstIter<'a, TGraph, TNode>
where
    TGraph: Tree<TNode>,
{
    pub fn new(tree: &'a TGraph, start_node: TNode) -> Self {
        let mut deque = VecDeque::new();
        deque.push_front(start_node);
        Self { tree, deque }
    }
}

impl<'a, TGraph, TNode> Iterator for TreeBreadthFirstIter<'a, TGraph, TNode>
where
    TGraph: Tree<TNode>,
{
    type Item = TNode;

    fn next(&mut self) -> Option<Self::Item> {
        if let Some(node) = self.deque.pop_front() {
            self.deque.extend(self.tree.children(&node).into_iter());
            Some(node)
        } else {
            None
        }
    }
}

pub struct TreeDepthFirstIter<'a, TGraph, TNode>
where
    TGraph: Tree<TNode>,
{
    tree: &'a TGraph,
    stack: Vec<TNode>,
}

impl<'a, TGraph, TNode> TreeDepthFirstIter<'a, TGraph, TNode>
where
    TGraph: Tree<TNode>,
{
    pub fn new(tree: &'a TGraph, start_state: TNode) -> Self {
        let mut stack = Vec::new();
        stack.push(start_state);
        Self { tree, stack }
    }
}

impl<'a, TGraph, TNode> Iterator for TreeDepthFirstIter<'a, TGraph, TNode>
where
    TGraph: Tree<TNode>,
{
    type Item = TNode;

    fn next(&mut self) -> Option<Self::Item> {
        if let Some(node) = self.stack.pop() {
            self.stack.extend(self.tree.children(&node).into_iter());
            Some(node)
        } else {
            None
        }
    }
}
