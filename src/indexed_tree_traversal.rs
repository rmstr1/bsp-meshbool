use std::collections::VecDeque;

pub trait Tree
where
    Self: Sized,
{
    type TIndex: Sized;
    fn children(&self, index: &Self::TIndex) -> Vec<Self::TIndex>;

    fn iter_breadth_first(&self, start_index: Self::TIndex) -> BreadthFirstIterator<'_, Self> {
        BreadthFirstIterator::new(self, start_index)
    }

    //fn iter_depth_first(self) -> DepthFirstIterator<Self> {
    //    DepthFirstIterator::new(self)
    //}
}

pub struct BreadthFirstIterator<'a, TGraph>
where
    TGraph: Tree,
{
    tree: &'a TGraph,
    deque: VecDeque<TGraph::TIndex>,
}

impl<'a, TGraph> BreadthFirstIterator<'a, TGraph>
where
    TGraph: Tree,
{
    pub fn new(tree: &'a TGraph, start_index: TGraph::TIndex) -> Self {
        let mut deque = VecDeque::new();
        deque.push_front(start_index);
        Self { tree, deque }
    }
}

impl<'a, TGraph> Iterator for BreadthFirstIterator<'a, TGraph>
where
    TGraph: Tree,
{
    type Item = TGraph::TIndex;

    fn next(&mut self) -> Option<Self::Item> {
        if let Some(index) = self.deque.pop_front() {
            self.deque.extend(self.tree.children(&index).into_iter());
            Some(index)
        } else {
            None
        }
    }
}

/*
pub struct DepthFirstIterator<TGraph>
where
    TGraph: Tree,
{
    stack: Vec<TGraph>,
}

impl<TGraph> DepthFirstIterator<TGraph>
where
    TGraph: Tree,
{
    pub fn new(start_state: TGraph) -> Self {
        let mut stack = Vec::new();
        stack.push(start_state);
        Self { stack }
    }
}

impl<TGraph> Iterator for DepthFirstIterator<TGraph>
where
    TGraph: Tree,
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
