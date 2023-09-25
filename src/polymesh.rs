use crate::bsp_tree::BspTree;
use crate::plane::Plane;
use crate::point::Point;
use gmath::vec3::Vec3;
use halfedge::halfedge_mesh::{Face, HalfedgeMesh};
use num_traits::{AsPrimitive, Euclid, PrimInt, Signed};
use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::fmt::Debug;
use std::hash::Hash;
use std::io::Result;

pub struct PolyMesh<F> {
    halfedge_mesh: HalfedgeMesh<Point<F>, Plane<F>>,
    vertex_reverse_mapping: BTreeMap<Point<F>, usize>,
}

impl<F> PolyMesh<F>
where
    F: PrimInt + Signed + Euclid + AsPrimitive<f64> + Debug + Hash,
{
    pub fn new() -> Self {
        Self {
            halfedge_mesh: HalfedgeMesh::new(),
            vertex_reverse_mapping: BTreeMap::new(),
        }
    }

    pub fn add_face(
        &mut self,
        face: Plane<F>,
        points: BTreeSet<Point<F>>,
        he_mapping: &mut HashMap<(usize, usize), usize>,
    ) {
        // TODO: use something like https://stackoverflow.com/questions/7369710/sorting-polygons-points

        // abort if face is degenerate
        let n_points = points.len();
        if n_points < 3 {
            dbg!("2 point face not inserted");
            return;
        }

        let verts: Vec<_> = points
            .into_iter()
            .map(|pt| (pt, Vec3::<f64>::new([pt.x.as_(), pt.y.as_(), pt.z.as_()]) / pt.w.as_()))
            .collect();

        let face_center = verts
            .iter()
            .fold(Vec3::<f64>::new([0.0, 0.0, 0.0]), |acc, (_pt, v)| acc + *v)
            / verts.len() as f64;
        let v_zero = (verts[0].1 - face_center).normalize();

        let face_normal_vec3 = Vec3::<f64>::new([face.a.as_(), face.b.as_(), face.c.as_()]).normalize();
        let angle_fn = move |v| v_zero.cross(v).dot(face_normal_vec3).atan2(v_zero.dot(v));

        let mut verts_and_angles: Vec<_> = verts
            .into_iter()
            .map(|(pt, vert)| (pt, vert, angle_fn((vert - face_center).normalize())))
            .collect();

        verts_and_angles.sort_by(|(_, _, a_angle), (_, _, b_angle)| a_angle.partial_cmp(b_angle).unwrap());

        let mut verts: Vec<_> = verts_and_angles
            .into_iter()
            .map(|(pt, _, _)| {
                if let Some(vert_id) = self.vertex_reverse_mapping.get(&pt) {
                    *vert_id
                } else {
                    let vert_id = self.halfedge_mesh.add_vertex(pt);
                    self.vertex_reverse_mapping.insert(pt, vert_id);
                    vert_id
                }
            })
            .collect();

        // make verts to tris
        let fan_center_id = verts.pop().unwrap();
        let tris: Vec<_> = verts
            .windows(2)
            .into_iter()
            .map(|window| {
                let b = window[0];
                let c = window[1];
                [fan_center_id, b, c]
            })
            .collect();

        for tri in tris {
            if let Ok(_face_id) = self.halfedge_mesh.add_face_unconnected(face, &tri, he_mapping) {
                //...
            } else {
                println!("face with {} verts already exists.", verts.len());
            }
        }
    }

    pub fn from_bsp_tree(tree: &BspTree<F>) -> Self {
        let mut polymesh = Self::new();
        let mut he_mapping = HashMap::new();

        let outer_faces = tree.outer_faces();

        println!("add_faces");
        for face in outer_faces {
            polymesh.add_face(face.plane, face.points, &mut he_mapping);
        }

        polymesh.halfedge_mesh.connect_boundaries(&he_mapping);

        //let collapse_count = polymesh.simplify();
        //dbg!(collapse_count);

        println!("polymesh finished!");
        polymesh
    }

    pub fn simplify(&mut self) -> usize {
        // count holes
        let n_holes_before = self
            .halfedge_mesh
            .verts
            .iter()
            .filter(|(vert_id, _vert)| {
                self.halfedge_mesh
                    .iter_vert_outgoing_halfedges(*vert_id)
                    .any(|(_, he)| he.face_id.is_none())
            })
            .count();
        println!(">>>> BEFORE simplifying: holes near ---> {} <--- verts", n_holes_before);

        //let mut cant_collapse = BTreeSet::new();
        let mut holes_found = 0;
        let mut remove_count = 0;

        // dont keep vert data in the queue because it might get updated during collapse.
        let mut vert_ids_queue: Vec<_> = self
            .halfedge_mesh
            .verts
            .iter()
            .map(|(vert_id, _vert)| vert_id)
            .collect();

        while let Some(vert_id) = vert_ids_queue.pop() {
            if !self.halfedge_mesh.verts.contains(vert_id) {
                continue;
            }
            let ff = self.halfedge_mesh.iter_vert_adjacent_faces(vert_id).next();
            if let Some((_fist_face_id, first_face)) = ff {
                let mut second_face: Option<Face<Plane<F>>> = None;
                if self
                    .halfedge_mesh
                    .iter_vert_adjacent_faces(vert_id)
                    .skip(1)
                    .all(|(_id, other_face)| {
                        first_face.data == other_face.data
                        //|| match second_face {
                        //    Some(second_face) => second_face.data == other_face.data,
                        //    _ => {
                        //        second_face = Some(other_face);
                        //        true
                        //    }
                        //}
                    })
                {
                    let vert = *self.halfedge_mesh.get_vert(vert_id);
                    let outgoing_halfedges: Vec<_> = self.halfedge_mesh.iter_vert_outgoing_halfedges(vert_id).collect();

                    let collapse_halfedge_id = if let Some((hole_he_id, _he)) = outgoing_halfedges
                        .iter()
                        .find(|(_hole_he_id, he)| he.face_id.is_none())
                        .copied()
                    {
                        // if there is a hole simplify collapse along the hole halfedge
                        // if there are more holes you cant without posibly enlarging the other hole.
                        holes_found += 1;
                        if outgoing_halfedges
                            .iter()
                            .filter(|(_hole_he_id, he)| he.face_id.is_none())
                            .count()
                            > 1
                        {
                            println!("two holes near vert {}", vert_id);
                            None
                        } else {
                            Some(Some(hole_he_id))
                        }
                    } else {
                        if second_face.is_none() {
                            let reflex_verts: Vec<_> = outgoing_halfedges
                                .iter()
                                .filter_map(|(b_id, b)| {
                                    // TODO: find reflex vert without converting to f64?
                                    let b_twin = self.halfedge_mesh.get_halfedge(b.twin_id);
                                    let b_next = self.halfedge_mesh.get_halfedge(b.next_id);

                                    let a_pt = self.halfedge_mesh.get_origin(b_twin.prev_id).data;
                                    let b_pt = self.halfedge_mesh.get_vert(b_next.origin_id).data;
                                    let c_pt = self.halfedge_mesh.get_origin(b_next.twin_id).data;

                                    let a_vec =
                                        Vec3::<f64>::new([a_pt.x.as_(), a_pt.y.as_(), a_pt.z.as_()]) / a_pt.w.as_();
                                    let b_vec =
                                        Vec3::<f64>::new([b_pt.x.as_(), b_pt.y.as_(), b_pt.z.as_()]) / b_pt.w.as_();
                                    let c_vec =
                                        Vec3::<f64>::new([c_pt.x.as_(), c_pt.y.as_(), c_pt.z.as_()]) / c_pt.w.as_();

                                    let ab = b_vec - a_vec;
                                    let bc = c_vec - b_vec;

                                    let face_normal = Vec3::<f64>::new([
                                        first_face.data.a.as_(),
                                        first_face.data.b.as_(),
                                        first_face.data.c.as_(),
                                    ])
                                    .normalize();

                                    let angle = (ab).cross(bc).dot(face_normal).atan2(ab.dot(bc));

                                    if angle < 0.0 {
                                        Some(b_id)
                                    } else {
                                        None
                                    }
                                })
                                .collect();
                            dbg!(reflex_verts.len());

                            if let Some(use_he_id) = reflex_verts.first() {
                                // collapse onto reflex vertex (certex of concave angle)
                                Some(Some(**use_he_id))
                            } else {
                                // no reflex vertex
                                Some(vert.outgoing_halfedge_id)
                            }
                        } else {
                            // if vert is between two planes; collapse along the plane border
                            let (outgoing_halfedge_id, _) = outgoing_halfedges
                                .iter()
                                .find(|(_, he)| he.face_id != self.halfedge_mesh.get_halfedge(he.twin_id).face_id)
                                .copied()
                                .unwrap();
                            Some(Some(outgoing_halfedge_id))
                        }
                    };

                    if let Some(collapse_halfedge_id) = collapse_halfedge_id {
                        {
                            if let Some(collapse_halfedge_id) = collapse_halfedge_id {
                                // ------------- dbg stuff ----------
                                let outs_len = self.halfedge_mesh.iter_vert_outgoing_halfedges(vert_id).count();
                                let real_outs_len = self
                                    .halfedge_mesh
                                    .halfedges
                                    .iter()
                                    .filter(|(_, he)| he.origin_id == vert_id)
                                    .count();

                                if outs_len != real_outs_len {
                                    dbg!(outs_len, real_outs_len);
                                }
                                // -----------------

                                let collapse_res = self.halfedge_mesh.collapse(collapse_halfedge_id);

                                if let Some(collapse_onto_vert_id) = collapse_res {
                                    // add collapse onto verts for second pass
                                    vert_ids_queue.push(collapse_onto_vert_id);
                                } else {
                                    println!("^^^^^ collapse failed for vert {}", vert_id);
                                }

                                // remove vert and from aux structure
                                self.vertex_reverse_mapping.remove(&vert.data);

                                remove_count += 1;

                                if remove_count >= 1000 {
                                    break;
                                }
                            }
                        }
                    }
                }
            }
        }

        println!(">>>> HOLES found during simplify: ---> {} <--- verts", holes_found);

        remove_count
    }

    pub fn save_to_obj(&self, save_dir: &str, filename: &str, unit_length: f64) -> Result<()> {
        println!("saving...");
        let res = self.halfedge_mesh.save_facelist_to_obj(save_dir, filename, |pt| {
            format!(
                "v {:.15} {:.15} {:.15}",
                (pt.x.as_() / pt.w.as_()) * unit_length,
                (pt.y.as_() / pt.w.as_()) * unit_length,
                (pt.z.as_() / pt.w.as_()) * unit_length
            )
        });
        println!("save finished!");
        res
    }
}
