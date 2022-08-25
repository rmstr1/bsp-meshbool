use std::collections::VecDeque;

pub trait TreeNode
where
    Self: Sized,
{
    fn children(&self) -> Vec<Self>;

    fn iter_breadth_first(self) -> BreadthFirstIterator<Self> {
        BreadthFirstIterator::new(self)
    }

    fn iter_depth_first(self) -> DepthFirstIterator<Self> {
        DepthFirstIterator::new(self)
    }
}

pub struct BreadthFirstIterator<TState>
where
    TState: TreeNode,
{
    deque: VecDeque<TState>,
}

impl<TState> BreadthFirstIterator<TState>
where
    TState: TreeNode,
{
    pub fn new(start_state: TState) -> Self {
        let mut deque = VecDeque::new();
        deque.push_front(start_state);
        Self { deque }
    }
}

impl<TState> Iterator for BreadthFirstIterator<TState>
where
    TState: TreeNode,
{
    type Item = TState;

    fn next(&mut self) -> Option<Self::Item> {
        if let Some(state) = self.deque.pop_front() {
            self.deque.extend(state.children().into_iter());
            Some(state)
        } else {
            None
        }
    }
}

pub struct DepthFirstIterator<TState>
where
    TState: TreeNode,
{
    stack: Vec<TState>,
}

impl<TState> DepthFirstIterator<TState>
where
    TState: TreeNode,
{
    pub fn new(start_state: TState) -> Self {
        let mut stack = Vec::new();
        stack.push(start_state);
        Self { stack }
    }
}

impl<TState> Iterator for DepthFirstIterator<TState>
where
    TState: TreeNode,
{
    type Item = TState;

    fn next(&mut self) -> Option<Self::Item> {
        while let Some(state) = self.stack.pop() {
            self.stack.extend(state.children().into_iter());
            return Some(state);
        }
        None
    }
}
