use slab::Slab;
use std::collections::{HashMap, HashSet};

pub type VertexId = usize;
pub type HalfedgeId = usize;
pub type FaceId = usize;

// references:
// https://kaba.hilvi.org/homepage/blog/halfedge/halfedge.htm

#[derive(Copy, Clone, Debug)]
pub struct Vertex<TData> {
    pub outgoing_halfedge_id: Option<HalfedgeId>, // one of the outgoing halfedges
    pub data: TData,                              // user supplied data
}

#[derive(Copy, Clone, Debug)]
pub struct Halfedge {
    pub origin_id: VertexId, // origin vertex
    pub face_id: Option<FaceId>,
    pub next_id: HalfedgeId, // next halfedge
    pub prev_id: HalfedgeId, // prev halfedge
}

/// Returns twin id of given halfedge id.
///
/// halfedges are always added and removed in pairs in the data structure;
/// therefore: id + 1 if id is even; id - 1 if id is odd.
/// and twin id does not need to be stored in the data.
pub fn twin_id(id: HalfedgeId) -> HalfedgeId {
    id ^ 1
}

#[derive(Copy, Clone, Debug)]
pub struct Face<TData> {
    pub halfedge_id: HalfedgeId, // one of the border halfedges
    pub data: TData,             // user supplied data
}

#[derive(Copy, Clone, Debug)]
pub struct HalfEdgeAlreadyExists;

impl<FNext> HalfedgeIter<FNext> {
    fn new(start_node: (HalfedgeId, Halfedge), next_fn: FNext) -> Self {
        Self {
            start_node: Some(start_node),
            current_node: None,
            next_fn,
        }
    }

    fn empty(next_fn: FNext) -> Self {
        Self {
            start_node: None,
            current_node: None,
            next_fn,
        }
    }
}

impl<FNext> Iterator for HalfedgeIter<FNext>
where
    FNext: FnMut(HalfedgeId, Halfedge) -> (HalfedgeId, Halfedge),
{
    type Item = (HalfedgeId, Halfedge);

    fn next(&mut self) -> Option<Self::Item> {
        self.current_node = if let Some(current_node) = self.current_node {
            let next_node = (self.next_fn)(current_node.0, current_node.1);
            if self
                .start_node
                .map(|(start_index, _)| next_node.0 == start_index)
                .unwrap_or(false)
            {
                return None;
            }
            Some(next_node)
        } else {
            self.start_node
        };
        self.current_node
    }
}

#[derive(Clone, Debug)]
pub struct HalfedgeTopology<TVertexData, TFaceData> {
    pub verts: Slab<Vertex<TVertexData>>, // TODO: private?
    pub halfedges: Slab<Halfedge>,        // TODO: private?
    pub faces: Slab<Face<TFaceData>>,     // TODO: private?
}

impl<TVertexData, TFaceData> HalfedgeTopology<TVertexData, TFaceData>
where
    TVertexData: Clone,
    TFaceData: Clone,
{
    pub fn halfedge(&self, id: HalfedgeId) -> &Halfedge {
        self.halfedges
            .get(id)
            .unwrap_or_else(|| panic!("Tried to access halfedge with id {id}, which does not exist."))
    }

    pub fn halfedge_mut(&mut self, id: HalfedgeId) -> &mut Halfedge {
        self.halfedges
            .get_mut(id)
            .unwrap_or_else(|| panic!("Tried to access halfedge with id {id}, which does not exist."))
    }

    pub fn vert(&self, id: VertexId) -> &Vertex<TVertexData> {
        self.verts
            .get(id)
            .unwrap_or_else(|| panic!("Tried to access vert with id {id}, which does not exist."))
    }

    pub fn vert_mut(&mut self, id: VertexId) -> &mut Vertex<TVertexData> {
        self.verts
            .get_mut(id)
            .unwrap_or_else(|| panic!("Tried to access vert with id {id}, which does not exist."))
    }

    pub fn face(&self, id: FaceId) -> &Face<TFaceData> {
        self.faces
            .get(id)
            .unwrap_or_else(|| panic!("Tried to access face with id {id}, which does not exist."))
    }

    pub fn face_mut(&mut self, id: FaceId) -> &mut Face<TFaceData> {
        self.faces
            .get_mut(id)
            .unwrap_or_else(|| panic!("Tried to access face with id {}, which does not exist.", id))
    }

    // === basic iterators===

    /// iterate outer half-edges with of the face, counterclockwise
    pub fn iter_halfedge_loop(&self, halfedge_id: HalfedgeId) -> impl Iterator<Item = (HalfedgeId, Halfedge)> {
        let start_halfedge = self.halfedge(halfedge_id);
        HalfedgeIter::new((halfedge_id, *start_halfedge), |_id, halfedge: Halfedge| {
            (halfedge.next_id, *self.halfedge(halfedge.next_id))
        })
    }

    /// iterate inner half-edges of the face, counterclockwise
    pub fn iter_face_inner_halfedges(&self, face_id: FaceId) -> impl Iterator<Item = (HalfedgeId, Halfedge)> {
        self.iter_halfedge_loop(self.face(face_id).halfedge_id)
    }

    /// iterate outer half-edges of the face, clockwise
    pub fn iter_face_outer_halfedges(&self, face_id: FaceId) -> impl Iterator<Item = (HalfedgeId, Halfedge)> {
        self.iter_face_inner_halfedges(face_id)
            .map(|(id, _halfedge)| (twin_id(id), *self.halfedge(twin_id(id))))
    }

    /// iterate half-edges with vert as origin (vertex umbrella), counterclockwise
    pub fn iter_vert_outgoing_halfedges(&self, vert_id: VertexId) -> impl Iterator<Item = (HalfedgeId, Halfedge)> {
        let next_fn = |_id, halfedge: Halfedge| {
            let next_index = twin_id(halfedge.prev_id);
            (next_index, *self.halfedge(next_index))
        };

        if let Some(start_index) = self.vert(vert_id).outgoing_halfedge_id {
            let start_halfedge = self.halfedge(start_index);
            HalfedgeIter::new((start_index, *start_halfedge), next_fn)
        } else {
            HalfedgeIter::empty(next_fn)
        }
    }

    /// iterate half-edges which point to vertex, counterclockwise
    pub fn iter_vert_incoming_halfedges(&self, vert_id: VertexId) -> impl Iterator<Item = (HalfedgeId, Halfedge)> {
        let next_fn = |id, _halfedge: Halfedge| {
            let next_index = self.halfedge(twin_id(id)).prev_id;
            (next_index, *self.halfedge(next_index))
        };

        // start with twin of vert
        if let Some(start_index) = self
            .vert(vert_id)
            .outgoing_halfedge_id
            .map(|halfedge_id| twin_id(halfedge_id))
        {
            let start_halfedge = self.halfedge(start_index);
            HalfedgeIter::new((start_index, *start_halfedge), next_fn)
        } else {
            HalfedgeIter::empty(next_fn)
        }
    }

    // === derived iterators ===

    /// counterclockwise
    pub fn iter_vert_adjacent_verts(&self, vert_id: VertexId) -> impl Iterator<Item = (VertexId, Vertex<TVertexData>)> {
        self.iter_vert_incoming_halfedges(vert_id)
            .map(|(_id, halfedge)| (halfedge.origin_id, self.vert(halfedge.origin_id).clone()))
    }

    /// counterclockwise
    pub fn iter_vert_adjacent_faces(&self, vert_id: VertexId) -> impl Iterator<Item = (FaceId, Face<TFaceData>)> {
        self.iter_vert_outgoing_halfedges(vert_id)
            .filter_map(|(_id, halfedge)| halfedge.face_id.map(|face_id| (face_id, self.face(face_id).clone())))
    }

    /// counterclockwise
    pub fn iter_face_adjacent_verts(&self, face_id: FaceId) -> impl Iterator<Item = (VertexId, Vertex<TVertexData>)> {
        self.iter_face_inner_halfedges(face_id)
            .map(|(_id, halfedge)| (halfedge.origin_id, self.vert(halfedge.origin_id).clone()))
    }

    /// counterclockwise
    pub fn iter_face_adjacent_faces(&self, face_id: FaceId) -> impl Iterator<Item = (FaceId, Face<TFaceData>)> {
        self.iter_face_outer_halfedges(face_id).filter_map(|(_id, halfedge)| {
            halfedge
                .face_id
                .map(|face_index| (face_index, self.face(face_index).clone()))
        })
    }

    // === more iterators ===

    /// returns a vec of all edges that are not next to holes.
    pub fn interior_edges(&self) -> Vec<([TVertexData; 2], [TFaceData; 2])> {
        let mut visited_hes = HashSet::new();
        let mut edges = Vec::with_capacity(self.halfedges.len() / 2);
        for (index, he) in self.halfedges.iter() {
            if !visited_hes.contains(&index) {
                let twin = self.halfedge(twin_id(index));

                if let (Some(he_face_id), Some(twin_face_id)) = (he.face_id, twin.face_id) {
                    edges.push((
                        [
                            self.vert(he.origin_id).data.clone(),
                            self.vert(twin.origin_id).data.clone(),
                        ],
                        [self.face(he_face_id).data.clone(), self.face(twin_face_id).data.clone()],
                    ));
                }

                visited_hes.insert(index);
                visited_hes.insert(twin_id(index));
            }
        }
        edges
    }

    // === insertion ===

    /// connection from a to b
    fn connect_halfedges(&mut self, a_id: HalfedgeId, b_id: HalfedgeId) {
        assert!(a_id != b_id);
        self.halfedge_mut(a_id).next_id = b_id;
        self.halfedge_mut(b_id).prev_id = a_id;
    }

    fn add_vertex(&mut self, data: TVertexData) -> VertexId {
        self.verts.insert(Vertex {
            outgoing_halfedge_id: None,
            data,
        })
    }

    // === queries ===

    pub fn is_border_vertex(&self, vert_id: VertexId) -> bool {
        self.iter_vert_outgoing_halfedges(vert_id)
            .any(|(_halfedge_id, halfedge)| halfedge.face_id.is_none())
    }

    // === ops ===

    pub fn fuse_2_vertex_face(&mut self, face_id: FaceId) {
        let face = self.faces.try_remove(face_id).unwrap();
        self.fuse_2_vertex_hole(face.halfedge_id)
    }

    fn fuse_2_vertex_hole(&mut self, he_id: HalfedgeId) {
        let he = *self.halfedge(he_id);
        let other_id = he.next_id;

        assert!(he.next_id == he.prev_id);

        // remove other halfedge
        let other_he = self.halfedges.try_remove(other_id).unwrap();
        let other_twin = self.halfedges.try_remove(twin_id(other_id)).unwrap();

        // remove removed halfedges from verts and face
        self.vert_mut(other_he.origin_id).outgoing_halfedge_id = Some(twin_id(he_id));
        self.vert_mut(other_twin.origin_id).outgoing_halfedge_id = Some(he_id);

        // connect face
        if let Some(face_id) = other_twin.face_id {
            self.face_mut(face_id).halfedge_id = he_id;
            self.halfedge_mut(he_id).face_id = Some(face_id);
        }

        // replace other_twin with he
        self.connect_halfedges(other_twin.prev_id, he_id);
        self.connect_halfedges(he_id, other_twin.next_id);
    }

    /// Collapse origin vertex of halfedge onto its dest vertex
    /// returns dest vertex id if collapse is possible.
    pub fn collapse_halfedge(&mut self, collapse_halfedge_id: HalfedgeId) -> Option<VertexId> {
        // TODO: handle collapse of boundary edge?
        let collapsed_halfedge = self.halfedge(collapse_halfedge_id);
        let collapsed_halfedge_twin_id = twin_id(collapse_halfedge_id);
        let collapsed_vert_id = collapsed_halfedge.origin_id;

        let collapsed_halfedge_twin = self.halfedge(collapsed_halfedge_twin_id);
        let collapsed_onto_vert_id = collapsed_halfedge_twin.origin_id;

        if collapsed_halfedge.next_id == collapsed_halfedge.prev_id {
            dbg!("2-vert-face or hole", collapse_halfedge_id, collapsed_halfedge.next_id);
            return None;
        }

        if collapsed_halfedge_twin.next_id == collapsed_halfedge_twin.prev_id {
            dbg!(
                "2-vert-twin-face or hole",
                collapsed_halfedge_twin_id,
                collapsed_halfedge_twin.next_id
            );
            return None;
        }

        if collapsed_vert_id == collapsed_onto_vert_id {
            dbg!(
                "wtf",
                collapsed_vert_id,
                collapse_halfedge_id,
                collapsed_halfedge,
                collapsed_halfedge_twin_id,
                collapsed_halfedge_twin
            );
            // TODO: handle wtf
            // happens when
            // collapsed_halfedge.next == collapsed_halfedge.prev == collapsed_halfedge_id !!
            return None;
        }

        let degenerate = collapsed_halfedge.next_id == collapsed_halfedge_twin_id
            || collapsed_halfedge.prev_id == collapsed_halfedge_twin_id;

        if degenerate {
            dbg!("degenerate", collapsed_vert_id);
            // TODO: handle degenerate
            return None;
        }

        let degenerate_twin = collapsed_halfedge_twin.next_id == collapse_halfedge_id
            || collapsed_halfedge_twin.prev_id == collapse_halfedge_id;
        if degenerate_twin {
            dbg!("degenerate_twin", collapsed_vert_id);
            // TODO: handle degenerate
            return None;
        }

        // stuff starts happemimg here vvvvvv ----------------------------

        let new_onto_vert_outgoing_halfedge_id =
            self.iter_vert_outgoing_halfedges(collapsed_onto_vert_id)
                .find_map(|(halfedge_id, _halfedge)| {
                    if halfedge_id != collapsed_halfedge_twin_id {
                        Some(halfedge_id)
                    } else {
                        None
                    }
                });

        // change origin of affected halfedges; TODO: mutable iterator?
        let outgoing_halfedges: Vec<_> = self
            .iter_vert_outgoing_halfedges(collapsed_halfedge.origin_id)
            .filter(|(halfedge_id, _halfedge)| *halfedge_id != collapse_halfedge_id)
            .collect();

        for (collapse_halfedge_id, _) in outgoing_halfedges {
            self.halfedge_mut(collapse_halfedge_id).origin_id = collapsed_onto_vert_id;
        }

        // reconnect vert onto vert if it was connected by collapsed_halfedge_twin_id
        self.vert_mut(collapsed_onto_vert_id).outgoing_halfedge_id = new_onto_vert_outgoing_halfedge_id;

        // remove vert and halfedges
        self.verts.try_remove(collapsed_vert_id);
        let removed_he = self.halfedges.try_remove(collapse_halfedge_id).unwrap();
        let removed_twin = self.halfedges.try_remove(collapsed_halfedge_twin_id).unwrap();

        // reconnect faces
        if let Some(face_id) = removed_he.face_id {
            let face = self.face_mut(face_id);
            if face.halfedge_id == collapse_halfedge_id {
                face.halfedge_id = removed_he.next_id;
            }
        }

        if let Some(twin_face_id) = removed_twin.face_id {
            let face = self.face_mut(twin_face_id);
            if face.halfedge_id == collapsed_halfedge_twin_id {
                face.halfedge_id = removed_twin.next_id;
            }
        }

        // reconnect halfedges;
        self.connect_halfedges(removed_he.prev_id, removed_he.next_id);
        self.connect_halfedges(removed_twin.prev_id, removed_twin.next_id);

        // remove degenerate (2-vertex) faces or holes
        let prev_he = self.halfedge(removed_he.prev_id);
        if prev_he.prev_id == prev_he.next_id {
            if let Some(face_id) = prev_he.face_id {
                self.fuse_2_vertex_face(face_id)
            } else {
                self.fuse_2_vertex_hole(removed_he.prev_id);
            }
        }

        let twin_prev_he = self.halfedge(removed_twin.prev_id);
        if twin_prev_he.prev_id == twin_prev_he.next_id {
            if let Some(twin_face_id) = twin_prev_he.face_id {
                self.fuse_2_vertex_face(twin_face_id)
            } else {
                self.fuse_2_vertex_hole(removed_twin.prev_id);
            }
        }

        Some(collapsed_onto_vert_id)
    }

    /// Delete vert on face; fill hole with new face if fill_face_data is specified; otherwise a hole is created
    /// NOTE: does not handle edge-only meshes correctly.
    /// returns the face id of the new face
    pub fn delete_vert(&mut self, vert_id: VertexId, fill_face_data: Option<TFaceData>) -> Option<FaceId> {
        let update_hes: Vec<_> = self.iter_vert_outgoing_halfedges(vert_id).collect();

        let face_loop_start_id = update_hes[0].1.next_id;

        self.verts.try_remove(vert_id);

        // remove halfedges, faces and reconnect new face loop
        for (out_he_id, _) in update_hes {
            let out_he = self.halfedges.try_remove(out_he_id).unwrap();
            let twin = self.halfedges.try_remove(twin_id(out_he_id)).unwrap();

            self.connect_halfedges(twin.prev_id, out_he.next_id);

            if let Some(face_id) = out_he.face_id {
                self.faces.try_remove(face_id);
            }
        }

        let new_face_id = if let Some(data) = fill_face_data {
            // add new face
            Some(self.faces.insert(Face {
                halfedge_id: face_loop_start_id,
                data,
            }))
        } else {
            None
        };

        // connect halfedges to face
        for (he_id, he) in self
            .iter_halfedge_loop(face_loop_start_id)
            .collect::<Vec<_>>()
            .into_iter()
        {
            self.halfedge_mut(he_id).face_id = new_face_id;
            self.vert_mut(he.origin_id).outgoing_halfedge_id = Some(he_id);
        }

        new_face_id
    }

    /// split face at halfedge origins
    /// returns Option<((left_he_id, right_he_id), face_id)>
    pub fn split_face(
        &mut self,
        a_he_id: HalfedgeId,
        b_he_id: HalfedgeId,
    ) -> Option<((HalfedgeId, HalfedgeId), FaceId)> {
        assert!(a_he_id != b_he_id);

        let a_copy = *self.halfedge(a_he_id);
        let b_copy = *self.halfedge(b_he_id);

        assert!(a_copy.face_id == b_copy.face_id);

        if let Some(face_id) = a_copy.face_id {
            let face = self.face_mut(face_id);

            // reconnect old face in case it is connected to a halfedge of the new face.
            face.halfedge_id = b_he_id;

            let data = face.data.clone();

            let new_face_id = self.faces.insert(Face { halfedge_id: 0, data });

            let new_he_id = self.halfedges.insert(Halfedge {
                origin_id: a_copy.origin_id,
                face_id: Some(face_id),
                next_id: b_he_id,
                prev_id: a_copy.prev_id,
            });
            let new_twin_id = self.halfedges.insert(Halfedge {
                origin_id: b_copy.origin_id,
                face_id: Some(new_face_id),
                next_id: a_he_id,
                prev_id: b_copy.prev_id,
            });

            self.face_mut(new_face_id).halfedge_id = new_twin_id;

            self.connect_halfedges(new_he_id, b_he_id);
            self.connect_halfedges(a_copy.prev_id, new_he_id);

            self.connect_halfedges(new_twin_id, a_he_id);
            self.connect_halfedges(b_copy.prev_id, new_twin_id);

            // connect halfedges of new face to face
            for (he_id, _he) in self.iter_halfedge_loop(new_twin_id).collect::<Vec<_>>().into_iter() {
                self.halfedge_mut(he_id).face_id = Some(new_face_id);
            }
            Some(((new_twin_id, new_he_id), new_face_id))
        } else {
            None
        }
    }

    /// split hole at halfedge origins
    /// returns Option<((left_he_id, right_he_id))>
    pub fn split_hole(&mut self, a_he_id: HalfedgeId, b_he_id: HalfedgeId) -> (HalfedgeId, HalfedgeId) {
        assert!(a_he_id != b_he_id);

        let a_copy = *self.halfedge(a_he_id);
        let b_copy = *self.halfedge(b_he_id);

        assert!(a_copy.face_id.is_none() && b_copy.face_id.is_none());

        let new_he_id = self.halfedges.insert(Halfedge {
            origin_id: a_copy.origin_id,
            face_id: None,
            next_id: b_he_id,
            prev_id: a_copy.prev_id,
        });

        let new_twin_id = self.halfedges.insert(Halfedge {
            origin_id: b_copy.origin_id,
            face_id: None,
            next_id: a_he_id,
            prev_id: b_copy.prev_id,
        });

        self.connect_halfedges(new_he_id, b_he_id);
        self.connect_halfedges(a_copy.prev_id, new_he_id);

        self.connect_halfedges(new_twin_id, a_he_id);
        self.connect_halfedges(b_copy.prev_id, new_twin_id);

        (new_twin_id, new_he_id)
    }

    /// Fill hole at hole_he_id
    /// returns face id of new face
    /// NOTE: this function does not check if the he face is None.
    pub fn fill_hole(&mut self, hole_he_id: HalfedgeId, data: TFaceData) -> FaceId {
        let fill_face_id = self.faces.insert(Face {
            halfedge_id: hole_he_id,
            data,
        });

        for (he_id, _he) in self.iter_halfedge_loop(hole_he_id).collect::<Vec<_>>().into_iter() {
            self.halfedge_mut(he_id).face_id = Some(fill_face_id);
        }

        fill_face_id
    }

    /// flips interior edge of a quad.
    /// panics if polygon is not a quad
    /// TODO: verts as input
    pub fn flip_inner_quad_edge(&mut self, he_id: HalfedgeId) {
        let he_copy = *self.halfedge(he_id);
        let twin_id = twin_id(he_id);
        let twin_copy = *self.halfedge(twin_id);

        assert!(self.iter_halfedge_loop(he_id).count() == 3);
        assert!(self.iter_halfedge_loop(twin_id).count() == 3);

        // reconnect verts that might lose their outgoing halfedges after flip
        self.vert_mut(he_copy.origin_id).outgoing_halfedge_id = Some(twin_copy.next_id);
        self.vert_mut(twin_copy.origin_id).outgoing_halfedge_id = Some(he_copy.next_id);

        // connect flipped halfedges to their new origin
        // TODO: use next.twin instead of prev in case we wabt edge lip for > 3 vert polygons
        self.halfedge_mut(he_id).origin_id = self.halfedge(twin_copy.prev_id).origin_id;
        self.halfedge_mut(twin_id).origin_id = self.halfedge(he_copy.prev_id).origin_id;

        // reconnect faces that might lose their connection during the flip
        if let Some(he_face_id) = he_copy.face_id {
            self.face_mut(he_face_id).halfedge_id = he_id;
        }
        if let Some(twin_face_id) = twin_copy.face_id {
            self.face_mut(twin_face_id).halfedge_id = twin_id;
        }

        // reconnect halfedges to the correct faces
        self.halfedge_mut(he_copy.next_id).face_id = twin_copy.face_id;
        self.halfedge_mut(twin_copy.next_id).face_id = he_copy.face_id;

        // connect prev/next of halfedges
        self.connect_halfedges(he_copy.next_id, twin_id);
        self.connect_halfedges(twin_id, twin_copy.prev_id);

        self.connect_halfedges(twin_copy.next_id, he_id);
        self.connect_halfedges(he_id, he_copy.prev_id);
    }

    pub fn merge(&mut self, other: &Self) {
        let mut vert_id_mapping = HashMap::with_capacity(other.verts.len());
        for (old_index, vert) in other.verts.iter() {
            let new_index = self.verts.insert(vert.clone());
            vert_id_mapping.insert(old_index, new_index);
        }

        let mut halfedge_id_mapping = HashMap::with_capacity(other.halfedges.len());
        for (old_index, he) in other.halfedges.iter() {
            let new_index = self.halfedges.insert(he.clone());
            halfedge_id_mapping.insert(old_index, new_index);
        }

        let mut face_id_mapping = HashMap::with_capacity(other.faces.len());
        for (old_index, face) in other.faces.iter() {
            let new_index = self.faces.insert(face.clone());
            face_id_mapping.insert(old_index, new_index);
        }

        for new_index in vert_id_mapping.values() {
            if let Some(vert) = self.verts.get_mut(*new_index) {
                vert.outgoing_halfedge_id = vert.outgoing_halfedge_id.map(|id| halfedge_id_mapping[&id]);
            }
        }

        for new_index in halfedge_id_mapping.values() {
            if let Some(he) = self.halfedges.get_mut(*new_index) {
                he.face_id = he.face_id.map(|id| face_id_mapping[&id]);
                he.origin_id = vert_id_mapping[&he.origin_id];
                he.prev_id = halfedge_id_mapping[&he.prev_id];
                he.next_id = halfedge_id_mapping[&he.next_id];
            }
        }

        for new_index in face_id_mapping.values() {
            if let Some(face) = self.faces.get_mut(*new_index) {
                face.halfedge_id = halfedge_id_mapping[&face.halfedge_id];
            }
        }
    }

    // === convers ===

    /// Convert to Facelist
    pub fn as_facelist(&self) -> (Vec<TVertexData>, Vec<Vec<usize>>) {
        // TODO: store vert enumeration id in vert struct?
        let vert_reverse_mapping: std::collections::HashMap<_, _> = self
            .verts
            .iter()
            .enumerate()
            .map(|(new_id, (old_id, _vert))| (old_id, new_id))
            .collect();

        let vert_list = self.verts.iter().map(|(_id, vert)| vert.data.clone()).collect();

        let face_list = self
            .faces
            .iter()
            .map(|(face_id, _face)| {
                self.iter_face_adjacent_verts(face_id)
                    .map(|(vert_id, _vert)| vert_reverse_mapping[&vert_id])
                    .collect()
            })
            .collect();

        (vert_list, face_list)
    }

    /// TODO: rename?
    pub fn faces(&self) -> Vec<(Vec<TVertexData>, TFaceData)> {
        self.faces
            .iter()
            .map(|(face_id, face)| {
                (
                    self.iter_face_adjacent_verts(face_id)
                        .map(|(_vert_id, vert)| vert.data)
                        .collect(),
                    face.data.clone(),
                )
            })
            .collect()
    }
}

pub struct HalfEdgeTopologyBuilder<TVertexData, TFaceData> {
    topo: HalfedgeTopology<TVertexData, TFaceData>,
    he_mapping: HashMap<(VertexId, VertexId), HalfedgeId>,
}

impl<TVertexData, TFaceData> HalfEdgeTopologyBuilder<TVertexData, TFaceData>
where
    TVertexData: Clone + core::fmt::Debug,
    TFaceData: Clone + core::fmt::Debug,
{
    pub fn new() -> Self {
        Self {
            topo: HalfedgeTopology {
                verts: Slab::new(),
                halfedges: Slab::new(),
                faces: Slab::new(),
            },
            he_mapping: HashMap::new(),
        }
    }

    pub fn from_adjacency_list() -> Self {
        unimplemented!()
    }

    pub fn add_vertex(&mut self, data: TVertexData) -> VertexId {
        self.topo.add_vertex(data)
    }

    /// Adds a face without connecting it to existing halfedges.
    /// This means for adjacent faces, two edges are added.
    pub fn add_face(
        &mut self,
        face_data: TFaceData,
        face_verts: &[VertexId],
    ) -> std::result::Result<usize, HalfEdgeAlreadyExists> {
        let mut face_verts: Vec<_> = face_verts.to_vec();

        let face_id = self.topo.faces.insert(Face {
            halfedge_id: 0,
            data: face_data,
        });

        face_verts.push(face_verts[0]);

        for window in face_verts.windows(2) {
            let a_vert_id = window[0];
            let b_vert_id = window[1];
            if self.he_mapping.contains_key(&(a_vert_id, b_vert_id)) {
                // return error when connecting 2 faces with different orientations to the same edge
                return Err(HalfEdgeAlreadyExists {});
            }
        }

        let mut edges: Vec<_> = face_verts
            .array_windows::<2>()
            .map(|window| {
                let [a_vert_id, b_vert_id] = *window;

                let halfedge_id = self.topo.halfedges.insert(Halfedge {
                    origin_id: a_vert_id,
                    face_id: Some(face_id),
                    next_id: 0,
                    prev_id: 0,
                });
                let _twin_id = self.topo.halfedges.insert(Halfedge {
                    origin_id: b_vert_id,
                    face_id: None,
                    next_id: 0,
                    prev_id: 0,
                });

                self.he_mapping.insert((a_vert_id, b_vert_id), halfedge_id);

                let a_vert = self.topo.vert_mut(a_vert_id);
                if a_vert.outgoing_halfedge_id.is_none() {
                    a_vert.outgoing_halfedge_id = Some(halfedge_id);
                }

                halfedge_id
            })
            .collect();

        self.topo.face_mut(face_id).halfedge_id = edges[0];

        edges.push(edges[0]);
        edges.push(edges[1]);
        // connect prev, new, origin
        for window in edges.array_windows::<3>().into_iter() {
            let [prev_he_id, he_id, next_he_id] = *window;

            let he = self.topo.halfedge_mut(he_id);
            he.next_id = next_he_id;
            he.prev_id = prev_he_id;

            let twin = self.topo.halfedge_mut(twin_id(he_id));
            twin.next_id = twin_id(prev_he_id);
            twin.prev_id = twin_id(next_he_id);
        }

        Ok(face_id)
    }

    fn merge_parallel_edges(&mut self, halfedge_id: HalfedgeId) -> Option<usize> {
        let he = self.topo.halfedge(halfedge_id).clone();
        let twin = self.topo.halfedge(twin_id(halfedge_id)).clone();
        let (a_vert_id, b_vert_id) = (he.origin_id, self.topo.halfedge(he.next_id).origin_id);
        if let Some(&other_he_id) = self.he_mapping.get(&(b_vert_id, a_vert_id)) {
            // remove other halfedge
            let other_he = self.topo.halfedges.try_remove(other_he_id).unwrap();
            let other_twin = self.topo.halfedges.try_remove(twin_id(other_he_id)).unwrap();

            // remove removed halfedged from face.
            self.topo.vert_mut(other_he.origin_id).outgoing_halfedge_id = Some(twin_id(halfedge_id));
            self.topo.vert_mut(other_twin.origin_id).outgoing_halfedge_id = Some(halfedge_id);

            // connect face
            if let Some(face_id) = other_he.face_id {
                self.topo.face_mut(face_id).halfedge_id = twin_id(halfedge_id);
                self.topo.halfedge_mut(twin_id(halfedge_id)).face_id = Some(face_id);
            }

            // connect boundaries
            if twin.next_id != twin_id(other_he_id) {
                self.topo.connect_halfedges(other_twin.prev_id, twin.next_id);
            }

            if twin.prev_id != twin_id(other_he_id) {
                self.topo.connect_halfedges(twin.prev_id, other_twin.next_id);
            }

            // replace other_he with twin
            self.topo.connect_halfedges(other_he.prev_id, twin_id(halfedge_id));
            self.topo.connect_halfedges(twin_id(halfedge_id), other_he.next_id);

            Some(other_he_id)
        } else {
            None
        }
    }

    /// to be called after final add_face_unconnected call during mesh construction;
    pub fn finalize(mut self) -> HalfedgeTopology<TVertexData, TFaceData> {
        // connect adjacent polygons along parallel edges
        let mut connected_set = HashSet::new();
        let he_ids = self
            .topo
            .halfedges
            .iter()
            .filter_map(|(he_id, he)| if he.face_id.is_some() { Some(he_id) } else { None })
            .collect::<Vec<_>>();

        for he_id in he_ids {
            if !connected_set.contains(&he_id) {
                if let Some(other_he_id) = self.merge_parallel_edges(he_id) {
                    connected_set.insert(other_he_id);
                }
            }
        }

        // Connect boundaries for single-vertex connections., e.g. around holes, TODO: cleanup, better doc
        let mut unconnected_single_vertex_bonds = HashMap::new();

        for (he_id, he) in self.topo.halfedges.iter() {
            if he.face_id.is_none()
                && !self
                    .topo
                    .iter_vert_outgoing_halfedges(he.origin_id)
                    .any(|(outgoing_he_id, _)| outgoing_he_id == he_id)
            {
                unconnected_single_vertex_bonds
                    .entry(he.origin_id)
                    .or_insert(Vec::new())
                    .push(he_id);
            }
        }

        for (vert_id, mut halfedge_ids) in unconnected_single_vertex_bonds {
            while let Some(he_id) = halfedge_ids.pop() {
                // check if there is already a connection to the other component via another halfedge;
                let he = self.topo.halfedge(he_id);
                let (incoming_he_id, incoming_he) = if let Some(res) =
                    self.topo.iter_halfedge_loop(he_id).find(|(search_he_id, _)| {
                        self.topo.halfedge(twin_id(*search_he_id)).origin_id == vert_id && *search_he_id != he.prev_id
                    }) {
                    res
                } else {
                    // otherwise, give me some outgoing he from vert;
                    // TODO?: reorder as in
                    // https://kaba.hilvi.org/homepage/blog/halfedge/halfedge.htm
                    // HalfMesh::makeAdjacent
                    if let Some(he) = self
                        .topo
                        .iter_vert_incoming_halfedges(vert_id)
                        .find(|(_id, he)| he.face_id.is_none())
                    {
                        he
                    } else {
                        // no outgoing he along unconnected border found => ignore disconnected vert
                        // TODO: assert?
                        continue;
                    }
                };

                let prev_id = he.prev_id;
                let other_next_id = incoming_he.next_id;

                self.topo.connect_halfedges(incoming_he_id, he_id);
                self.topo.connect_halfedges(prev_id, other_next_id);
            }
        }

        self.topo
    }
}

struct HalfedgeIter<FNext> {
    start_node: Option<(HalfedgeId, Halfedge)>,
    current_node: Option<(HalfedgeId, Halfedge)>,
    next_fn: FNext,
}

#[cfg(test)]
mod tests {
    use super::*;

    fn gen_3_by_3_hem() -> HalfedgeTopology<[f32; 3], ()> {
        // 5--4--7
        // |  |  |
        // 3--2--6
        // |  |  |
        // 0--1--8
        let mut builder = HalfEdgeTopologyBuilder::<[f32; 3], ()>::new();

        for _ in 0..9 {
            builder.add_vertex([0.0, 0.0, 0.0]);
        }

        let added_face = builder.add_face((), &[0, 1, 2, 3]);
        assert!(added_face.is_ok());

        let added_face_2 = builder.add_face((), &[3, 2, 4, 5]);
        assert!(added_face_2.is_ok());

        let added_face_3 = builder.add_face((), &[4, 2, 6, 7]);
        assert!(added_face_3.is_ok());

        let added_face_4 = builder.add_face((), &[6, 2, 1, 8]);

        assert!(added_face_4.is_ok());
        builder.finalize()
    }

    #[test]
    fn test_outer_edge() {
        let hem = gen_3_by_3_hem();
        let outer_edge_loop: Vec<_> = hem
            .iter_halfedge_loop(1)
            .map(|(_id, halfedge)| halfedge.origin_id)
            .collect();
        assert_eq!(outer_edge_loop.len(), 8);
        assert_eq!(outer_edge_loop, vec![1, 0, 3, 5, 4, 7, 6, 8]);
    }

    #[test]
    fn test_iter_outgoing_edges_count() {
        let hem = gen_3_by_3_hem();
        let outgoing_0 = hem.iter_vert_outgoing_halfedges(0).collect::<Vec<_>>();
        dbg!(&outgoing_0);
        assert_eq!(outgoing_0.len(), 2);
        assert_eq!(hem.iter_vert_outgoing_halfedges(1).count(), 3);
        assert_eq!(hem.iter_vert_outgoing_halfedges(2).count(), 4);
        assert_eq!(hem.iter_vert_outgoing_halfedges(3).count(), 3);
        assert_eq!(hem.iter_vert_outgoing_halfedges(4).count(), 3);
        assert_eq!(hem.iter_vert_outgoing_halfedges(5).count(), 2);
        assert_eq!(hem.iter_vert_outgoing_halfedges(6).count(), 3);
        assert_eq!(hem.iter_vert_outgoing_halfedges(7).count(), 2);
        assert_eq!(hem.iter_vert_outgoing_halfedges(8).count(), 2);
    }

    #[test]
    fn test_outer_edge_single_vertex_connected() {
        let mut builder = HalfEdgeTopologyBuilder::<(), ()>::new();

        for _ in 0..5 {
            builder.add_vertex(());
        }

        let _ = builder.add_face((), &[0, 1, 2]);
        let _ = builder.add_face((), &[3, 2, 4]);
        let hem = builder.finalize();

        //dbg!(&hem.faces);
        dbg!(&hem.as_facelist().1);
        let outer_edge_loop: Vec<_> = hem
            .iter_halfedge_loop(1)
            .map(|(_id, halfedge)| halfedge.origin_id)
            .collect();

        dbg!(&outer_edge_loop);

        assert_eq!(outer_edge_loop.len(), 6);
        assert_eq!(outer_edge_loop, vec![1, 0, 2, 3, 4, 2]);
    }

    #[test]
    fn test_many_single_vertex_connections() {
        let mut builder = HalfEdgeTopologyBuilder::<(), ()>::new();

        for _ in 0..7 {
            builder.add_vertex(());
        }

        let _ = builder.add_face((), &[0, 1, 2]);
        let _ = builder.add_face((), &[3, 1, 4]);
        let _ = builder.add_face((), &[5, 1, 3, 6, 2]);
        let hem = builder.finalize();

        let outer_edge_loop: Vec<_> = hem
            .iter_halfedge_loop(1)
            .map(|(_id, halfedge)| halfedge.origin_id)
            .collect();

        assert_eq!(outer_edge_loop.len(), 6);
        assert_eq!(outer_edge_loop, vec![1, 0, 2, 6, 3, 4]);

        let inner_hole_loop: Vec<_> = hem
            .iter_halfedge_loop(3)
            .map(|(_id, halfedge)| halfedge.origin_id)
            .collect();

        assert_eq!(inner_hole_loop.len(), 3);
        assert_eq!(inner_hole_loop, vec![2, 1, 5]);
    }

    #[test]
    fn test_triple_inner_hole() {
        let mut builder = HalfEdgeTopologyBuilder::<(), ()>::new();

        for _ in 0..6 {
            builder.add_vertex(());
        }

        let _ = builder.add_face((), &[0, 1, 2]);
        let _ = builder.add_face((), &[3, 1, 4]);
        let _ = builder.add_face((), &[2, 3, 5]);
        let hem = builder.finalize();

        let outer_edge_loop: Vec<_> = hem
            .iter_halfedge_loop(1)
            .map(|(_id, halfedge)| halfedge.origin_id)
            .collect();

        dbg!(&outer_edge_loop);

        assert_eq!(outer_edge_loop.len(), 6);
        assert_eq!(outer_edge_loop, vec![1, 0, 2, 5, 3, 4]);

        let inner_hole_loop: Vec<_> = hem
            .iter_halfedge_loop(3)
            .map(|(_id, halfedge)| halfedge.origin_id)
            .collect();

        assert_eq!(inner_hole_loop.len(), 3);
        assert_eq!(inner_hole_loop, vec![2, 1, 3]);
    }

    #[test]
    fn test_edge_collapse() {
        let mut hem = gen_3_by_3_hem();
        let collapse_halfedge_id = hem.vert(2).outgoing_halfedge_id.unwrap();
        let collapse_halfedge_twin_id = twin_id(collapse_halfedge_id);
        let collapse_onto_vert_id = hem.halfedge(collapse_halfedge_twin_id).origin_id;

        hem.collapse_halfedge(hem.vert(2).outgoing_halfedge_id.unwrap());

        assert!(hem.verts.get(2).is_none());
        assert!(hem.halfedges.get(collapse_halfedge_id).is_none());
        assert!(hem.halfedges.get(collapse_halfedge_twin_id).is_none());
        assert_eq!(hem.iter_vert_outgoing_halfedges(collapse_onto_vert_id).count(), 5);
        assert_eq!(hem.iter_vert_incoming_halfedges(collapse_onto_vert_id).count(), 5);
    }

    #[test]
    fn test_multi_edge_collapse() {
        let mut hem = gen_3_by_3_hem();

        hem.collapse_halfedge(hem.vert(0).outgoing_halfedge_id.unwrap());
        hem.collapse_halfedge(hem.vert(7).outgoing_halfedge_id.unwrap());
        hem.collapse_halfedge(hem.vert(8).outgoing_halfedge_id.unwrap());
        hem.collapse_halfedge(hem.vert(5).outgoing_halfedge_id.unwrap());

        let collapse_halfedge_id = hem.vert(2).outgoing_halfedge_id.unwrap();
        let collapse_halfedge_twin_id = twin_id(collapse_halfedge_id);
        let collapse_onto_vert_id = hem.halfedge(collapse_halfedge_twin_id).origin_id;
        hem.collapse_halfedge(collapse_halfedge_id);

        dbg!(1);
        dbg!(collapse_onto_vert_id);
        let outgoing_onto = hem
            .iter_vert_outgoing_halfedges(collapse_onto_vert_id)
            .collect::<Vec<_>>();
        dbg!(outgoing_onto);
        let incoming_onto = hem
            .iter_vert_incoming_halfedges(collapse_onto_vert_id)
            .collect::<Vec<_>>();
        dbg!(incoming_onto);

        dbg!(&hem.as_facelist().1);

        assert_eq!(hem.iter_vert_outgoing_halfedges(collapse_onto_vert_id).count(), 3);

        assert_eq!(hem.iter_vert_incoming_halfedges(collapse_onto_vert_id).count(), 3);
    }

    #[test]
    fn test_edge_collapse_2() {
        let mut builder = HalfEdgeTopologyBuilder::<(), ()>::new();

        for _ in 0..6 {
            builder.add_vertex(());
        }

        let _ = builder.add_face((), &[0, 1, 2]);
        let _ = builder.add_face((), &[0, 3, 2, 4, 5]);
        let mut hem = builder.finalize();

        dbg!(&hem.verts);
        dbg!(&hem.halfedges);
        dbg!(&hem.faces);
        dbg!(&hem.as_facelist().1);
        dbg!(&hem.vert(3).outgoing_halfedge_id);

        hem.collapse_halfedge(hem.vert(3).outgoing_halfedge_id.unwrap());

        dbg!(&hem.halfedges);
        dbg!(&hem.as_facelist().1);
    }
}
