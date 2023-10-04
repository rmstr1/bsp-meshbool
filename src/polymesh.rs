use crate::bsp_tree::BspTree;
use crate::plane::Plane;
use crate::point::Point;
use gmath::vec3::Vec3;
use halfedge::halfedge_mesh::{Face, HalfedgeMesh};
use num_traits::{AsPrimitive, Euclid, NumAssign, PrimInt, Signed};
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
    F: PrimInt + Signed + Euclid + NumAssign + AsPrimitive<f64> + Debug + Hash,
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
        // abort if face is degenerate
        let n_points = points.len();
        if n_points < 3 {
            println!("2 vertex-face not inserted!");
            return;
        }

        let verts: Vec<_> = points
            .into_iter()
            .map(|pt| {
                (
                    pt,
                    Vec3::<f64>::new([pt.x().as_(), pt.y().as_(), pt.z().as_()]) / pt.w().as_(),
                )
            })
            .collect();

        let face_center = verts
            .iter()
            .fold(Vec3::<f64>::new([0.0, 0.0, 0.0]), |acc, (_pt, v)| acc + *v)
            / verts.len() as f64;
        let v_zero = (verts[0].1 - face_center).normalize();

        let face_normal = face.normal_direction();
        let face_normal_f64 =
            Vec3::<f64>::new([face_normal.x().as_(), face_normal.y().as_(), face_normal.z().as_()]).normalize();
        let angle_fn = move |v| v_zero.cross(v).dot(face_normal_f64).atan2(v_zero.dot(v));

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
                println!("failed to add face.");
            }
        }
    }

    pub fn from_bsp_tree(tree: &BspTree<F>) -> Self {
        let mut polymesh = Self::new();
        let mut he_mapping = HashMap::new();

        let boundary_polygons = tree.boundary_polygons();

        for face in boundary_polygons {
            polymesh.add_face(face.plane, face.points, &mut he_mapping);
        }

        polymesh.halfedge_mesh.connect_boundaries(&he_mapping);

        polymesh
    }

    pub fn simplify(&mut self) -> usize {
        let holes_count = self
            .halfedge_mesh
            .verts
            .iter()
            .filter(|(vert_id, _vert)| {
                self.halfedge_mesh
                    .iter_vert_outgoing_halfedges(*vert_id)
                    .any(|(_, he)| he.face_id.is_none())
            })
            .count();

        assert!(holes_count == 0);

        // dont keep vert data in the queue because it might get updated during collapse.
        let mut vert_ids_queue: Vec<_> = self
            .halfedge_mesh
            .verts
            .iter()
            .map(|(vert_id, _vert)| vert_id)
            .collect();

        let mut remove_count = 0;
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
                    .all(|(_id, check_face)| {
                        first_face.data == check_face.data
                            || match second_face {
                                Some(second_face) => second_face.data == check_face.data,
                                _ => {
                                    second_face = Some(check_face);
                                    true
                                }
                            }
                    })
                {
                    let vert = *self.halfedge_mesh.get_vert(vert_id);
                    let t_vec = Vec3::<f64>::new([vert.data.x().as_(), vert.data.y().as_(), vert.data.z().as_()])
                        / vert.data.w().as_();

                    if second_face.is_none() {
                        // all neighbouring faces of the vertex are in the same plane

                        let fill_face_data = self
                            .halfedge_mesh
                            .iter_vert_adjacent_faces(vert_id)
                            .next()
                            .unwrap()
                            .1
                            .data;
                        let fill_face_id = self.halfedge_mesh.delete_vert(vert_id, Some(fill_face_data)).unwrap();
                        let fill_face = self.halfedge_mesh.get_face(fill_face_id);

                        let face_normal = fill_face.data.normal_direction();
                        let face_normal_f64 =
                            Vec3::<f64>::new([face_normal.x().as_(), face_normal.y().as_(), face_normal.z().as_()])
                                .normalize();

                        // triangulate fill face
                        if self.halfedge_mesh.iter_halfedge_loop(fill_face.halfedge_id).count() == 2 {
                            self.halfedge_mesh.fuse_2_vertex_face(fill_face_id);
                        } else {
                            self.triangulate_star_shaped_polygon(
                                fill_face.halfedge_id,
                                face_normal_f64,
                                t_vec,
                                fill_face.data,
                                vert.data,
                            );
                        }

                        // remove vert and from aux structure
                        self.vertex_reverse_mapping.remove(&vert.data);
                    } else {
                        // all neighbouring faces of the vertex are in one of exactly two differen planes

                        let border_hes: Vec<_> = self
                            .halfedge_mesh
                            .iter_vert_outgoing_halfedges(vert_id)
                            .filter(|(_, he)| {
                                let twin = self.halfedge_mesh.get_halfedge(he.twin_id);
                                let face_a = self.halfedge_mesh.get_face(he.face_id.unwrap());
                                let face_b = self.halfedge_mesh.get_face(twin.face_id.unwrap());
                                face_a.data != face_b.data
                            })
                            .collect();

                        assert!(border_hes.len() == 2);

                        let (_, a_he) = border_hes[0];
                        let (_, b_he) = border_hes[1];

                        let a_face_data = self.halfedge_mesh.get_face(a_he.face_id.unwrap()).data;
                        let b_face_data = self.halfedge_mesh.get_face(b_he.face_id.unwrap()).data;

                        let a_connect_he_id = a_he.next_id;
                        let b_connect_he_id = b_he.next_id;

                        // remove vertex, split resulting hole where vertes was connected between the two planes; fill holes with saved face data.
                        self.halfedge_mesh.delete_vert(vert_id, None);

                        let _ = self.halfedge_mesh.split_hole(a_connect_he_id, b_connect_he_id);

                        let a_face_id = self.halfedge_mesh.fill_hole(a_connect_he_id, a_face_data);
                        let b_face_id = self.halfedge_mesh.fill_hole(b_connect_he_id, b_face_data);

                        // triangulate polygon on each side
                        if self.halfedge_mesh.iter_halfedge_loop(a_connect_he_id).count() == 2 {
                            self.halfedge_mesh.fuse_2_vertex_face(a_face_id);
                        } else {
                            let a_face_normal = a_face_data.normal_direction();
                            let a_face_normal_f64 = Vec3::<f64>::new([
                                a_face_normal.x().as_(),
                                a_face_normal.y().as_(),
                                a_face_normal.z().as_(),
                            ])
                            .normalize();
                            self.triangulate_star_shaped_polygon(
                                a_connect_he_id,
                                a_face_normal_f64,
                                t_vec,
                                a_face_data,
                                vert.data,
                            );
                        }

                        if self.halfedge_mesh.iter_halfedge_loop(b_connect_he_id).count() == 2 {
                            self.halfedge_mesh.fuse_2_vertex_face(b_face_id);
                        } else {
                            let b_face_normal = b_face_data.normal_direction();
                            let b_face_normal_f64 = Vec3::<f64>::new([
                                b_face_normal.x().as_(),
                                b_face_normal.y().as_(),
                                b_face_normal.z().as_(),
                            ])
                            .normalize();
                            self.triangulate_star_shaped_polygon(
                                b_connect_he_id,
                                b_face_normal_f64,
                                t_vec,
                                b_face_data,
                                vert.data,
                            );
                        }
                    }

                    remove_count += 1;
                }
            }
        }

        remove_count
    }

    /// http://www.cs.uu.nl/research/techreps/repo/CS-1980/1980-03.pdf
    /// a_he_id: id of a inner halfedge of the polygon
    /// face_normal: face normal of the polygon
    /// t_vec: a point in the kernel of the star shaped polygon
    ///
    /// TODO: dont convert to f64 points; use exact arithmetic to test concavity of edges etc.
    fn triangulate_star_shaped_polygon(
        &mut self,
        mut a_he_id: usize,
        face_normal: Vec3<f64>,
        t_vec: Vec3<f64>,
        face_plane: Plane<F>,
        t_pt: Point<F>,
    ) {
        let mut last_loop_cut_count = 0;
        let mut stopcheck_he_id = a_he_id;
        loop {
            let a_he = self.halfedge_mesh.get_halfedge(a_he_id);
            let b_he_id = a_he.next_id;
            let b_he = self.halfedge_mesh.get_halfedge(b_he_id);
            let c_he_id = b_he.next_id;
            let c_he = self.halfedge_mesh.get_halfedge(c_he_id);

            if c_he.next_id == a_he_id {
                // remaining face is a triangle;
                break;
            }

            let a_pt = self.halfedge_mesh.get_vert(a_he.origin_id).data;
            let b_pt = self.halfedge_mesh.get_vert(b_he.origin_id).data;
            let c_pt = self.halfedge_mesh.get_vert(c_he.origin_id).data;

            let a_vec = Vec3::<f64>::new([a_pt.x().as_(), a_pt.y().as_(), a_pt.z().as_()]) / a_pt.w().as_();
            let b_vec = Vec3::<f64>::new([b_pt.x().as_(), b_pt.y().as_(), b_pt.z().as_()]) / b_pt.w().as_();
            let c_vec = Vec3::<f64>::new([c_pt.x().as_(), c_pt.y().as_(), c_pt.z().as_()]) / c_pt.w().as_();

            let ba = a_vec - b_vec;
            let bc = c_vec - b_vec;
            let angle = (bc).cross(ba).dot(face_normal).atan2(bc.dot(ba));

            // angle_t to check if the point is outside of the triangle;
            let ta = a_vec - t_vec;
            let tc = c_vec - t_vec;
            let angle_t = (ta).cross(tc).dot(face_normal).atan2(ta.dot(tc));

            let can_triangulate_angle = angle >= 0.0 && angle_t >= 0.0;

            // -- new
            //let test_plane = face_plane.perpendicular_plane_containing_points(&a_pt, &c_pt); // TODO: fix this plane!!!!
            let test_plane = Point::new(F::zero(), F::zero(), F::zero(), F::one())
                .wedge(&a_pt)
                .wedge(&c_pt);
            let b_classify = b_pt.classify(&test_plane);
            let t_classify = t_pt.classify(&test_plane);
            let can_triangulate = b_classify == F::zero() || t_classify != F::zero() && b_classify != t_classify; // invariant wrt plane orientation, except if t_classify is 0.
                                                                                                                  // TODO: fix endles loops due to t_classify == 0?

            //if can_triangulate_angle != can_triangulate {
            //    println!(
            //        "angle and plane test disagree; angle: {}, can_triangulate: {}, b_classify: {:?}, t_classify: {:?}",
            //        angle, can_triangulate, b_classify, t_classify
            //    );
            //}

            if can_triangulate_angle {
                if let Some(((_, right_he_id), _)) = self.halfedge_mesh.split_face(a_he_id, c_he_id) {
                    last_loop_cut_count += 1;
                    stopcheck_he_id = right_he_id;
                }
                a_he_id = c_he_id;
            } else {
                a_he_id = b_he_id;
            }

            // prevent endless loop (happens if order of verts is clockwise for some reason)
            if a_he_id == stopcheck_he_id {
                if last_loop_cut_count == 0 {
                    println!("endless loop detected; caused by zero-width or reverse order triangle.");
                    break;
                }
                last_loop_cut_count = 0;
            }
        }
    }

    pub fn save_to_obj(&self, save_dir: &str, filename: &str, unit_length: f64) -> Result<()> {
        let res = self.halfedge_mesh.save_facelist_to_obj(save_dir, filename, |pt| {
            format!(
                "v {:.15} {:.15} {:.15}",
                (pt.x().as_() / pt.w().as_()) * unit_length,
                (pt.y().as_() / pt.w().as_()) * unit_length,
                (pt.z().as_() / pt.w().as_()) * unit_length
            )
        });
        res
    }

    pub fn save_to_obj_y_up(&self, save_dir: &str, filename: &str, unit_length: f64) -> Result<()> {
        let res = self.halfedge_mesh.save_facelist_to_obj(save_dir, filename, |pt| {
            format!(
                "v {:.15} {:.15} {:.15}",
                (pt.x().as_() / pt.w().as_()) * unit_length,
                (pt.z().as_() / pt.w().as_()) * unit_length,
                (-pt.y().as_() / pt.w().as_()) * unit_length
            )
        });
        res
    }
}
