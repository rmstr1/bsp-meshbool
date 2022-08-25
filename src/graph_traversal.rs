use std::collections::HashSet;
use std::collections::VecDeque;
use std::hash::Hash;

pub trait GraphNode<TIndex>
where
    Self: Sized,
    TIndex: Copy + Clone + Eq + Hash + Sized,
{
    fn index(&self) -> TIndex;

    fn children(&self) -> Vec<Self>;

    fn iter_breadth_first(self) -> BreadthFirstIterator<Self, TIndex> {
        BreadthFirstIterator::new(self)
    }

    fn iter_depth_first(self) -> DepthFirstIterator<Self, TIndex> {
        DepthFirstIterator::new(self)
    }
}

pub struct BreadthFirstIterator<TState, TIndex>
where
    TState: GraphNode<TIndex>,
    TIndex: Copy + Clone + Eq + Hash + Sized,
{
    deque: VecDeque<TState>,
    marked_set: HashSet<TIndex>,
}

impl<TState, TIndex> BreadthFirstIterator<TState, TIndex>
where
    TState: GraphNode<TIndex>,
    TIndex: Copy + Clone + Eq + Hash + Sized,
{
    pub fn new(start_state: TState) -> Self {
        let mut deque = VecDeque::new();
        let mut marked_set = HashSet::new();
        marked_set.insert(start_state.index());
        deque.push_front(start_state);
        Self { deque, marked_set }
    }
}

impl<TState, TIndex> Iterator for BreadthFirstIterator<TState, TIndex>
where
    TState: GraphNode<TIndex>,
    TIndex: Copy + Clone + Eq + Hash + Sized,
{
    type Item = TState;

    fn next(&mut self) -> Option<Self::Item> {
        let marked_set = &mut self.marked_set;
        if let Some(state) = self.deque.pop_front() {
            let unmarked_children = state.children().into_iter().filter_map(|child_state| {
                let child_index = child_state.index();
                if marked_set.contains(&child_index) {
                    None
                } else {
                    marked_set.insert(child_index);
                    Some(child_state)
                }
            });
            self.deque.extend(unmarked_children);
            Some(state)
        } else {
            None
        }
    }
}

pub struct DepthFirstIterator<TState, TIndex>
where
    TState: GraphNode<TIndex>,
    TIndex: Copy + Clone + Eq + Hash + Sized,
{
    stack: Vec<TState>,
    marked_set: HashSet<TIndex>,
}

impl<TState, TIndex> DepthFirstIterator<TState, TIndex>
where
    TState: GraphNode<TIndex>,
    TIndex: Copy + Clone + Eq + Hash + Sized,
{
    pub fn new(start_state: TState) -> Self {
        let mut stack = Vec::new();
        stack.push(start_state);
        Self {
            stack,
            marked_set: HashSet::new(),
        }
    }
}

impl<TState, TIndex> Iterator for DepthFirstIterator<TState, TIndex>
where
    TState: GraphNode<TIndex>,
    TIndex: Copy + Clone + Eq + Hash + Sized,
{
    type Item = TState;

    fn next(&mut self) -> Option<Self::Item> {
        let marked_set = &mut self.marked_set;
        while let Some(state) = self.stack.pop() {
            let index = state.index();

            if marked_set.contains(&index) {
                continue;
            }

            marked_set.insert(index);
            self.stack.extend(state.children().into_iter());
            return Some(state);
        }
        None
    }
}
