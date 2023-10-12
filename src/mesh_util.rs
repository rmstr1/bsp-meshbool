// NOTE: triangles are facing out if ring indices are provided in counterclockwise order
pub fn ring_triangles(a_indices: &[usize], b_indices: &[usize]) -> Vec<[usize; 3]> {
    assert!(a_indices.len() == a_indices.len());
    assert!(a_indices.len() > 3);

    let mut res = Vec::with_capacity(a_indices.len() * 2);

    let mut a_cycle: Vec<_> = a_indices.iter().collect();
    a_cycle.push(a_cycle[0]);
    let mut b_cycle: Vec<_> = b_indices.iter().collect();
    b_cycle.push(b_cycle[0]);

    for (a_window, b_window) in a_cycle.windows(2).zip(b_cycle.windows(2)) {
        let a_left = *a_window[0];
        let a_right = *a_window[1];
        let b_left = *b_window[0];
        let b_right = *b_window[1];

        res.push([a_left, a_right, b_right]);
        res.push([b_right, b_left, a_left]);
    }

    res
}
