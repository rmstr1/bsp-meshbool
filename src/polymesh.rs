use crate::bsp_tree::BspTree;
use crate::plane::Plane;
use crate::point::Point;
use gmath::vec3::Vec3;
use halfedge::halfedge_mesh::{HalfedgeMesh, InsertOrRef};
use num_traits::{AsPrimitive, PrimInt, Signed};
use std::collections::{HashMap, HashSet};
use std::fmt::Debug;
use std::hash::Hash;
use std::io::Result;

pub struct PolyMesh<F> {
    halfedge_mesh: HalfedgeMesh<Point<F>>,
    face_mapping: HashMap<usize, Plane<F>>,
    vertex_reverse_mapping: HashMap<Point<F>, usize>,
}

impl<F> PolyMesh<F>
where
    F: PrimInt + Signed + AsPrimitive<f64> + Debug + Hash,
{
    pub fn new() -> Self {
        Self {
            halfedge_mesh: HalfedgeMesh::new(),
            face_mapping: HashMap::new(),
            vertex_reverse_mapping: HashMap::new(),
        }
    }

    pub fn add_face(&mut self, face: Plane<F>, points: HashSet<Point<F>>) {
        // TODO: use something like https://stackoverflow.com/questions/7369710/sorting-polygons-points

        // abort if face is degenerate
        let n_points = points.len();
        if n_points < 3 {
            return;
        }

        let verts: Vec<_> = points
            .into_iter()
            .map(|pt| (pt, Vec3::new([pt.x.as_(), pt.y.as_(), pt.z.as_()]) / pt.w.as_()))
            .collect();

        let face_center = verts.iter().fold(Vec3::new([0.0, 0.0, 0.0]), |acc, (_pt, v)| acc + *v) / verts.len() as f64;
        let v_zero = (verts[0].1 - face_center).normalize();

        let face_normal_vec3 = Vec3::new([face.a.as_(), face.b.as_(), face.c.as_()]).normalize();
        let angle_fn = move |v| v_zero.cross(v).dot(face_normal_vec3).atan2(v_zero.dot(v));

        let mut verts_and_angles: Vec<_> = verts
            .into_iter()
            .map(|(pt, vert)| (pt, vert, angle_fn((vert - face_center).normalize())))
            .collect();

        verts_and_angles.sort_by(|(_, _, a_angle), (_, _, b_angle)| a_angle.partial_cmp(b_angle).unwrap());

        let vertex_insertions: Vec<_> = verts_and_angles
            .into_iter()
            .map(|(pt, _, _)| {
                if let Some(vert_id) = self.vertex_reverse_mapping.get(&pt) {
                    InsertOrRef::Ref(*vert_id)
                } else {
                    InsertOrRef::Insert(pt)
                }
            })
            .collect();

        if let Some((face_id, inserted_verts)) = self.halfedge_mesh.try_add_face(&vertex_insertions) {
            self.face_mapping.insert(face_id, face);
            self.vertex_reverse_mapping
                .extend(inserted_verts.into_iter().map(|(vert_id, vert)| (vert, vert_id)))
        }
    }

    pub fn from_bsp_tree(tree: &BspTree<F>) -> Self {
        let mut polymesh = Self::new();

        let outer_faces = tree.outer_faces();

        for face in outer_faces {
            polymesh.add_face(face.plane, face.points);
        }

        let collapse_count = polymesh.simplify();
        dbg!(collapse_count);

        polymesh
    }

    pub fn simplify(&mut self) -> usize {
        let mut remove_count = 0;

        let deg_faces: Vec<_> = self
            .halfedge_mesh
            .faces
            .iter()
            .filter(|(face_id, _face)| self.halfedge_mesh.iter_face_inner_halfedges(*face_id).count() < 3)
            .collect();

        dbg!(deg_faces);

        while let Some((_collapse_vert_id, collapse_vert)) =
            self.halfedge_mesh.verts.iter().find_map(|(vert_id, vert)| {
                let (first_face_id, _face) = self.halfedge_mesh.iter_vert_adjacent_faces(vert_id).next()?;

                let first_plane = self.face_mapping.get(&first_face_id)?;
                if self
                    .halfedge_mesh
                    .iter_vert_adjacent_faces(vert_id)
                    .skip(1)
                    .all(|(other_face_id, _face)| first_plane == self.face_mapping.get(&other_face_id).unwrap())
                {
                    Some((vert_id, *vert))
                } else {
                    None
                }
            })
        {
            if let Some(collapse_halfedge_id) = collapse_vert.outgoing_halfedge_id {
                let removed_face_ids = self.halfedge_mesh.collapse(collapse_halfedge_id);

                // remove vert and possibly removed faces from aux structures
                for face_id in removed_face_ids {
                    self.face_mapping.remove(&face_id);
                }
                self.vertex_reverse_mapping.remove(&collapse_vert.data);

                remove_count += 1;

                if remove_count >= 1 {
                    break;
                }
            }
        }

        /*
        let collapse_vert_ids: Vec<_> = self
            .halfedge_mesh
            .verts
            .iter()
            .filter_map(|(vert_id, _vert)| {
                let (face_id, _face) = self.halfedge_mesh.iter_vert_adjacent_faces(vert_id).next()?;
                let plane = self.face_mapping.get(&face_id)?;
                if self
                    .halfedge_mesh
                    .iter_vert_adjacent_faces(vert_id)
                    .skip(1)
                    .all(|(other_face_id, _face)| plane == self.face_mapping.get(&other_face_id).unwrap())
                {
                    Some(vert_id)
                } else {
                    None
                }
            })
            .collect();

        for vert_id in collapse_vert_ids {
            let vert = self.halfedge_mesh.get_vert(vert_id);
            dbg!(vert_id, vert.data);
            if let Some(collapse_halfedge_id) = vert.outgoing_halfedge_id {
                self.halfedge_mesh.collapse(collapse_halfedge_id);
                remove_count += 1;
            }
            if remove_count > 1 {
                return 1;
            }
        }*/

        remove_count
    }

    pub fn save_to_obj(&self, save_dir: &str, filename: &str) -> Result<()> {
        self.halfedge_mesh.save_facelist_to_obj(save_dir, filename, |pt| {
            format!(
                "v {:.15} {:.15} {:.15}",
                pt.x.as_() / pt.w.as_(),
                pt.y.as_() / pt.w.as_(),
                pt.z.as_() / pt.w.as_()
            )
        })
    }
}
