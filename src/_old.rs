/// test collision by testing for a separating axis
/// Note: shapes that share the same plane count as non-colliding.
/// Note: intersect always returns false when self is degenerate (0-volume)
/// Note: this test is ONLY for when self is a polygon and other_points lie on the same plane as this polygon(=polygon_plane)
/// TODO: refactor into polygon struce
pub fn polygon_collides_with_point_set(&self, other_points: &[Point<F>], polygon_plane: PlaneIndex) -> bool {
    // collision if it does not contain any plane that separates self.points and other_points
    !self
        .planes
        .iter()
        .filter(|(plane_id, _plane)| **plane_id != polygon_plane)
        .any(|(_plane_id, plane)| {
            // classify the first point not on the plane; all other points of self are on this side since self is convex.
            let a = self
                .points
                .iter()
                .find_map(|(point, _)| {
                    let classify = point.classify(*plane);
                    if classify != F::zero() {
                        Some(classify)
                    } else {
                        None
                    }
                })
                .unwrap_or(F::zero());
            // check if all other_points are either on- or on the other side of the plane
            other_points
                .iter()
                .map(|point| point.classify(*plane))
                .all(|classify| classify == F::zero() || classify != a)
        })
}

/// Finds all edges in nlogn amortized time;
pub fn edges(&self) -> Vec<(Point<F>, Point<F>)> {
    let mut tuples: Vec<_> = self
        .points
        .iter()
        .flat_map(|(point, plane_ids)| {
            [
                (SortedTuple::new(plane_ids[0], plane_ids[1]), *point),
                (SortedTuple::new(plane_ids[1], plane_ids[2]), *point),
                (SortedTuple::new(plane_ids[2], plane_ids[0]), *point),
            ]
        })
        .collect();

    tuples.sort_unstable_by_key(|(plane_ids, _)| *plane_ids);

    tuples
        .windows(2) // TODO: once it is stable use array_windows::<2>
        .filter_map(|window| {
            let a = window[0];
            let b = window[1];
            if a.0 == b.0 {
                Some((a.1, b.1))
            } else {
                None
            }
        })
        .collect()
}
