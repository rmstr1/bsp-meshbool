use crate::bsp_tree::BspTree;
use crate::primitives_3d::{Plane3D, Point3D};
use gmath::vec3::Vec3;
use halfedge::halfedge_mesh::{Face, HalfedgeMesh};
use num_traits::{NumAssignRef, NumRef, One, Signed, Zero};
use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::fmt::Debug;
use std::io::Result;

pub struct PolyMesh<F> {
    halfedge_mesh: HalfedgeMesh<Point3D<F>, Plane3D<F>>,
    vertex_reverse_mapping: BTreeMap<Point3D<F>, usize>,
    test_cantaddafaces: Vec<Vec<usize>>,
}

impl<F> PolyMesh<F>
where
    F: Clone + NumRef + NumAssignRef + Signed + Zero + One + PartialOrd + Ord + Eq + Debug,
{
    pub fn new() -> Self {
        Self {
            halfedge_mesh: HalfedgeMesh::new(),
            vertex_reverse_mapping: BTreeMap::new(),
            test_cantaddafaces: Vec::new(),
        }
    }

    pub fn add_face(
        &mut self,
        face: Plane3D<F>,
        points: BTreeSet<Point3D<F>>,
        he_mapping: &mut HashMap<(usize, usize), usize>,
        f64_converter_fn: impl Fn(&F) -> f64,
    ) {
        // abort if face is degenerate
        let n_points = points.len();
        if n_points < 3 {
            println!("2 vertex-face not inserted!");
            return;
        }

        let proj_verts: Vec<_> = points.into_iter().collect();
        let colinearity_test_line = proj_verts[0].inner.wedge(proj_verts[1].inner.clone());
        if proj_verts.iter().skip(2).all(|test_pt| {
            let f = Plane3D {
                inner: colinearity_test_line.wedge(test_pt.inner.clone()),
            };
            f.x() == &F::zero() && f.y() == &F::zero() && f.z() == &F::zero()
        }) {
            println!("colinear face not inserted");
        }

        let verts: Vec<_> = proj_verts
            .into_iter()
            .map(|pt| {
                let vec_64 = Vec3::<f64>::new([
                    f64_converter_fn(pt.x()),
                    f64_converter_fn(pt.y()),
                    f64_converter_fn(pt.z()),
                ]) / f64_converter_fn(pt.w());
                (pt, vec_64)
            })
            .collect();

        let face_center = verts
            .iter()
            .fold(Vec3::<f64>::new([0.0, 0.0, 0.0]), |acc, (_pt, v)| acc + *v)
            / verts.len() as f64;
        let v_zero = (verts[0].1 - face_center).normalize();

        let face_normal = face.normal_direction();
        let face_normal_f64 = Vec3::<f64>::new([
            f64_converter_fn(face_normal.x()),
            f64_converter_fn(face_normal.y()),
            f64_converter_fn(face_normal.z()),
        ])
        .normalize();
        let angle_fn = move |v| v_zero.cross(v).dot(face_normal_f64).atan2(v_zero.dot(v));

        let mut verts_and_angles: Vec<_> = verts
            .into_iter()
            .map(|(pt, vert)| (pt, vert, angle_fn((vert - face_center).normalize())))
            .collect();

        verts_and_angles.sort_by(|(_, _, a_angle), (_, _, b_angle)| a_angle.partial_cmp(b_angle).unwrap());

        let mut vert_ids: Vec<_> = verts_and_angles
            .into_iter()
            .map(|(pt, _, _)| {
                if let Some(vert_id) = self.vertex_reverse_mapping.get(&pt) {
                    *vert_id
                } else {
                    let vert_id = self.halfedge_mesh.add_vertex(pt.clone());
                    self.vertex_reverse_mapping.insert(pt, vert_id);
                    vert_id
                }
            })
            .collect();

        // Add polygon
        if let Ok(_face_id) = self
            .halfedge_mesh
            .add_face_unconnected(face.clone(), &vert_ids, he_mapping)
        {
            //...
        } else {
            println!("failed to add face.");
            self.test_cantaddafaces.push(vert_ids);
        }

        // make verts to tris
        /*let fan_center_id = vert_ids.pop().unwrap();
        let tris: Vec<_> = vert_ids
            .windows(2)
            .into_iter()
            .map(|window| {
                let b = window[0];
                let c = window[1];
                [fan_center_id, b, c]
            })
            .collect();

        for tri in tris {
            // TODO: dont add colinear tris!
            if let Ok(_face_id) = self
                .halfedge_mesh
                .add_face_unconnected(face.clone(), &vert_ids, he_mapping)
            {
                //...
            } else {
                println!("failed to add face.");
                //let mut tri_rev = tri.to_vec();
                //tri_rev.reverse();
                //println!("tried to add reverse face, result:");
                //let res = self
                //    .halfedge_mesh
                //    .add_face_unconnected(face.clone(), &tri_rev, he_mapping);
            }
        }*/
    }

    pub fn from_bsp_tree(tree: &BspTree<F, 3>, f64_converter_fn: impl Fn(&F) -> f64) -> Self {
        let mut polymesh = Self::new();
        let mut he_mapping = HashMap::new();

        let boundary_polygons = tree.boundary_polygons();

        for face in boundary_polygons {
            polymesh.add_face(face.dual_point, face.points, &mut he_mapping, &f64_converter_fn);
        }

        polymesh.halfedge_mesh.connect_boundaries(&he_mapping);

        // test studd TODO: rm,
        let test_verts: Vec<_> = polymesh
            .halfedge_mesh
            .verts
            .iter()
            .map(|(_id, vert)| {
                Vec3::<f64>::new([
                    f64_converter_fn(vert.data.x()),
                    f64_converter_fn(vert.data.y()),
                    f64_converter_fn(vert.data.z()),
                ]) / f64_converter_fn(vert.data.w())
                    / 100.0
            })
            .collect();

        crate::util::save_facelist_to_obj_y_up("meshes", "test_unadded", &test_verts, &polymesh.test_cantaddafaces);
        // ----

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
                let mut second_face: Option<Face<Plane3D<F>>> = None;
                if self
                    .halfedge_mesh
                    .iter_vert_adjacent_faces(vert_id)
                    .skip(1)
                    .all(|(_id, check_face)| {
                        first_face.data == check_face.data
                            || match &second_face {
                                Some(second_face) => second_face.data == check_face.data,
                                _ => {
                                    second_face = Some(check_face);
                                    true
                                }
                            }
                    })
                {
                    let vert = self.halfedge_mesh.get_vert(vert_id).clone();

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

                        // triangulate fill face
                        if self.halfedge_mesh.iter_halfedge_loop(fill_face.halfedge_id).count() == 2 {
                            self.halfedge_mesh.fuse_2_vertex_face(fill_face_id);
                        } else {
                            self.triangulate_star_shaped_polygon(
                                fill_face.halfedge_id,
                                fill_face.data.clone(),
                                vert.data.clone(),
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

                        let a_face_data = self.halfedge_mesh.get_face(a_he.face_id.unwrap()).data.clone();
                        let b_face_data = self.halfedge_mesh.get_face(b_he.face_id.unwrap()).data.clone();

                        let a_connect_he_id = a_he.next_id;
                        let b_connect_he_id = b_he.next_id;

                        // remove vertex, split resulting hole where vertes was connected between the two planes; fill holes with saved face data.
                        self.halfedge_mesh.delete_vert(vert_id, None);

                        let _ = self.halfedge_mesh.split_hole(a_connect_he_id, b_connect_he_id);

                        let a_face_id = self.halfedge_mesh.fill_hole(a_connect_he_id, a_face_data.clone());
                        let b_face_id = self.halfedge_mesh.fill_hole(b_connect_he_id, b_face_data.clone());

                        // triangulate polygon on each side
                        if self.halfedge_mesh.iter_halfedge_loop(a_connect_he_id).count() == 2 {
                            self.halfedge_mesh.fuse_2_vertex_face(a_face_id);
                        } else {
                            self.triangulate_star_shaped_polygon(a_connect_he_id, a_face_data, vert.data.clone());
                        }

                        if self.halfedge_mesh.iter_halfedge_loop(b_connect_he_id).count() == 2 {
                            self.halfedge_mesh.fuse_2_vertex_face(b_face_id);
                        } else {
                            self.triangulate_star_shaped_polygon(b_connect_he_id, b_face_data, vert.data);
                        }
                    }

                    remove_count += 1;
                }
            }
        }
        dbg!(remove_count);
        remove_count
    }

    /// http://www.cs.uu.nl/research/techreps/repo/CS-1980/1980-03.pdf
    /// a_he_id: id of a inner halfedge of the polygon
    /// face_normal: face normal of the polygon
    /// t_vec: a point in the kernel of the star shaped polygon
    ///
    /// TODO: dont convert to f64 points; use exact arithmetic to test concavity of edges etc.
    fn triangulate_star_shaped_polygon(&mut self, mut a_he_id: usize, face_plane: Plane3D<F>, t_pt: Point3D<F>) {
        let mut last_loop_cut_count = 0;
        let mut stopcheck_he_id = a_he_id;
        let mut skip_checks = false;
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

            let can_triangulate = skip_checks || {
                let a_pt = &self.halfedge_mesh.get_vert(a_he.origin_id).data;
                let b_pt = &self.halfedge_mesh.get_vert(b_he.origin_id).data;
                let c_pt = &self.halfedge_mesh.get_vert(c_he.origin_id).data;

                let test_plane = face_plane.perpendicular_plane_containing_points(a_pt, c_pt);
                let b_classify = b_pt.classify_by(&test_plane);
                let t_classify = t_pt.classify_by(&test_plane);

                (b_classify != F::zero()) && (t_classify != F::zero()) && (b_classify != t_classify)
            };

            if can_triangulate {
                if let Some(((_, right_he_id), _)) = self.halfedge_mesh.split_face(a_he_id, c_he_id) {
                    last_loop_cut_count += 1;
                    stopcheck_he_id = right_he_id;
                }
                a_he_id = c_he_id;
            } else {
                a_he_id = b_he_id;
            }

            // prevent endless loop (happens if al remaining verts are colinear; therefore just triangulate the remaining verts.)
            if a_he_id == stopcheck_he_id {
                if last_loop_cut_count == 0 {
                    skip_checks = true;
                }
                last_loop_cut_count = 0;
            }
        }
    }

    pub fn save_to_obj_y_up(
        &self,
        save_dir: &str,
        filename: &str,
        unit_length: f64,
        f64_converter_fn: impl Fn(&F) -> f64,
    ) -> Result<()> {
        let res = self.halfedge_mesh.save_facelist_to_obj(save_dir, filename, |pt| {
            format!(
                "v {:.15} {:.15} {:.15}",
                (f64_converter_fn(pt.x()) / f64_converter_fn(pt.w())) * unit_length,
                (f64_converter_fn(pt.z()) / f64_converter_fn(pt.w())) * unit_length,
                -(f64_converter_fn(pt.y()) / f64_converter_fn(pt.w())) * unit_length,
            )
        });
        res
    }
}
