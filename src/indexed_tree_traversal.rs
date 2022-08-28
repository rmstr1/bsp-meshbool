use std::collections::VecDeque;

pub trait Tree<TNode>
where
    Self: Sized,
{
    fn children(&self, node: &TNode) -> Vec<TNode>;

    fn iter_breadth_first(&self, start_node: TNode) -> BreadthFirstIterator<'_, Self, TNode> {
        BreadthFirstIterator::new(self, start_node)
    }

    //fn iter_depth_first(self) -> DepthFirstIterator<Self> {
    //    DepthFirstIterator::new(self)
    //}
}

pub struct BreadthFirstIterator<'a, TGraph, TNode>
where
    TGraph: Tree<TNode>,
{
    tree: &'a TGraph,
    deque: VecDeque<TNode>,
}

impl<'a, TGraph, TNode> BreadthFirstIterator<'a, TGraph, TNode>
where
    TGraph: Tree<TNode>,
{
    pub fn new(tree: &'a TGraph, start_node: TNode) -> Self {
        let mut deque = VecDeque::new();
        deque.push_front(start_node);
        Self { tree, deque }
    }
}

impl<'a, TGraph, TNode> Iterator for BreadthFirstIterator<'a, TGraph, TNode>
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

/*
pub struct DepthFirstIterator<TGraph>
where
    TGraph: Tree<TNode>,
{
    stack: Vec<TGraph>,
}

impl<TGraph> DepthFirstIterator<TGraph>
where
    TGraph: Tree<TNode>,
{
    pub fn new(start_state: TGraph) -> Self {
        let mut stack = Vec::new();
        stack.push(start_state);
        Self { stack }
    }
}

impl<TGraph> Iterator for DepthFirstIterator<TGraph>
where
    TGraph: Tree<TNode>,
{
    type Item = TGraph;

    fn next(&mut self) -> Option<Self::Item> {
        while let Some(state) = self.stack.pop() {
            self.stack.extend(state.children().into_iter());
            return Some(state);
        }
        None
    }
}
*/
