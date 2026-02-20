use crate::bsp::BspTree;
use crate::primitives::{Plane3D, Point3D};
use crate::trait_aliases::OrderedField;
use gmath::Vec3;
use halfedge::{Face, HalfedgeTopology};
use num_bigint::ToBigInt;
use num_integer::Integer;
use num_traits::ToPrimitive;
use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::io::Result;

pub struct PolyMesh<F> {
    pub halfedge_topo: HalfedgeTopology<Point3D<F>, Plane3D<F>>,
    vertex_reverse_mapping: BTreeMap<Point3D<F>, usize>, // TODO: move to builder structure? only used during build.
}

impl<F> PolyMesh<F>
where
    F: OrderedField,
{
    pub fn new() -> Self {
        Self {
            halfedge_topo: HalfedgeTopology::new(),
            vertex_reverse_mapping: BTreeMap::new(),
        }
    }

    pub fn add_face(
        &mut self,
        face: Plane3D<F>,
        points: BTreeSet<Point3D<F>>,
        he_mapping: &mut HashMap<(usize, usize), usize>,
    ) where
        F: ToPrimitive,
    {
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
            f.is_degenerate()
        }) {
            println!("colinear face not inserted");
        }

        // TODO sort vertices ccw without any conversions to f64
        let verts: Vec<_> = proj_verts
            .into_iter()
            .map(|pt| {
                let vec_64 = Vec3::<f64>::new([
                    pt.x().to_f64().unwrap(),
                    pt.y().to_f64().unwrap(),
                    pt.z().to_f64().unwrap(),
                ]) / pt.w().to_f64().unwrap();
                (pt, vec_64)
            })
            .collect();

        let face_center = verts
            .iter()
            .fold(Vec3::<f64>::new([0.0, 0.0, 0.0]), |acc, (_pt, v)| acc + *v)
            / verts.len() as f64;
        let v_zero = (verts[0].1 - face_center).normalize();

        let face_normal_f64 = face.normal_vector_f64();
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
                    let vert_id = self.halfedge_topo.add_vertex(pt.clone());
                    self.vertex_reverse_mapping.insert(pt, vert_id);
                    vert_id
                }
            })
            .collect();

        // make verts to tris
        // TODO: triangle strip, not fan...
        let fan_center_id = vert_ids.pop().unwrap();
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
            if let Ok(_face_id) = self.halfedge_topo.add_face_unconnected(face.clone(), &tri, he_mapping) {
                //...
            } else {
                // try reverse order // TODO:there must be a better way
                if let Ok(_face_id) =
                    self.halfedge_topo
                        .add_face_unconnected(face.clone(), &[tri[2], tri[1], tri[0]], he_mapping)
                {
                    println!("inserted face {:?} in reverse order.", &tri);
                    //...
                } else {
                    println!("failed to add face {:?}", &tri);
                }
            }
        }
    }

    fn from_bsp_tree_core(tree: &BspTree<F, 3>, remove_t_shaped_connections: bool) -> Self
    where
        F: ToPrimitive,
    {
        let mut polymesh = Self::new();
        let mut he_mapping = HashMap::new();

        for face in tree.boundary_polygons(remove_t_shaped_connections) {
            polymesh.add_face(face.hyperplane, face.points, &mut he_mapping);
        }

        polymesh.halfedge_topo.connect_boundaries(&he_mapping);

        polymesh
    }

    pub fn from_bsp_tree(tree: &BspTree<F, 3>) -> Self
    where
        F: ToPrimitive,
    {
        Self::from_bsp_tree_core(tree, true)
    }

    /// Does not remove t-shaped connections, therefore mesh generally is not a manifold and cant ba simplified
    pub fn preview_from_bsp_tree(tree: &BspTree<F, 3>) -> Self
    where
        F: ToPrimitive,
    {
        Self::from_bsp_tree_core(tree, false)
    }

    pub fn simplify(&mut self) -> std::result::Result<u32, ()> {
        let holes_count = self
            .halfedge_topo
            .verts
            .iter()
            .filter(|(vert_id, _vert)| {
                self.halfedge_topo
                    .iter_vert_outgoing_halfedges(*vert_id)
                    .any(|(_, he)| he.face_id.is_none())
            })
            .count();

        if holes_count != 0 {
            return Err(());
        }

        // dont keep vert data in the queue because it might get updated during collapse.
        let mut vert_ids_queue: Vec<_> = self
            .halfedge_topo
            .verts
            .iter()
            .map(|(vert_id, _vert)| vert_id)
            .collect();

        let mut remove_count = 0;
        while let Some(vert_id) = vert_ids_queue.pop() {
            if !self.halfedge_topo.verts.contains(vert_id) {
                continue;
            }

            let ff = self.halfedge_topo.iter_vert_adjacent_faces(vert_id).next();
            if let Some((_fist_face_id, first_face)) = ff {
                let mut second_face: Option<Face<Plane3D<F>>> = None;
                if self
                    .halfedge_topo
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
                    let vert = self.halfedge_topo.vert(vert_id).clone();

                    if second_face.is_none() {
                        // all neighbouring faces of the vertex are in the same plane

                        let fill_face_data = self
                            .halfedge_topo
                            .iter_vert_adjacent_faces(vert_id)
                            .next()
                            .unwrap()
                            .1
                            .data;
                        let fill_face_id = self.halfedge_topo.delete_vert(vert_id, Some(fill_face_data)).unwrap();
                        let fill_face = self.halfedge_topo.face(fill_face_id);

                        // triangulate fill face
                        if self.halfedge_topo.iter_halfedge_loop(fill_face.halfedge_id).count() == 2 {
                            self.halfedge_topo.fuse_2_vertex_face(fill_face_id);
                        } else {
                            self.triangulate_star_shaped_polygon(
                                fill_face.halfedge_id,
                                fill_face.data.clone(),
                                vert.data.clone(),
                            );
                        }
                    } else {
                        // all neighbouring faces of the vertex are in one of exactly two differen planes

                        let border_hes: Vec<_> = self
                            .halfedge_topo
                            .iter_vert_outgoing_halfedges(vert_id)
                            .filter(|(_, he)| {
                                let twin = self.halfedge_topo.halfedge(he.twin_id);
                                let face_a = self.halfedge_topo.face(he.face_id.unwrap());
                                let face_b = self.halfedge_topo.face(twin.face_id.unwrap());
                                face_a.data != face_b.data
                            })
                            .collect();

                        assert!(border_hes.len() == 2);

                        let (_, a_he) = border_hes[0];
                        let (_, b_he) = border_hes[1];

                        let a_face_data = self.halfedge_topo.face(a_he.face_id.unwrap()).data.clone();
                        let b_face_data = self.halfedge_topo.face(b_he.face_id.unwrap()).data.clone();

                        let a_connect_he_id = a_he.next_id;
                        let b_connect_he_id = b_he.next_id;

                        // remove vertex, split resulting hole where vertes was connected between the two planes; fill holes with saved face data.
                        self.halfedge_topo.delete_vert(vert_id, None);

                        let _ = self.halfedge_topo.split_hole(a_connect_he_id, b_connect_he_id);

                        let a_face_id = self.halfedge_topo.fill_hole(a_connect_he_id, a_face_data.clone());
                        let b_face_id = self.halfedge_topo.fill_hole(b_connect_he_id, b_face_data.clone());

                        // triangulate polygon on each side
                        if self.halfedge_topo.iter_halfedge_loop(a_connect_he_id).count() == 2 {
                            self.halfedge_topo.fuse_2_vertex_face(a_face_id);
                        } else {
                            self.triangulate_star_shaped_polygon(a_connect_he_id, a_face_data, vert.data.clone());
                        }

                        if self.halfedge_topo.iter_halfedge_loop(b_connect_he_id).count() == 2 {
                            self.halfedge_topo.fuse_2_vertex_face(b_face_id);
                        } else {
                            self.triangulate_star_shaped_polygon(b_connect_he_id, b_face_data, vert.data);
                        }
                    }

                    remove_count += 1;
                }
            }
        }
        Ok(remove_count)
    }

    pub fn merge(&mut self, other: &Self) {
        self.halfedge_topo.merge(&other.halfedge_topo);
    }

    /// http://www.cs.uu.nl/research/techreps/repo/CS-1980/1980-03.pdf
    /// a_he_id: id of a inner halfedge of the polygon
    /// face_plane: face plane of the polygon
    /// t_pt: a point in the kernel of the star shaped polygon
    ///
    /// TODO: dont convert to f64 points; use exact arithmetic to test concavity of edges etc.
    fn triangulate_star_shaped_polygon(&mut self, mut a_he_id: usize, face_plane: Plane3D<F>, t_pt: Point3D<F>) {
        let mut last_loop_cut_count = 0;
        let mut stopcheck_he_id = a_he_id;
        let mut skip_checks = false;
        loop {
            let a_he = self.halfedge_topo.halfedge(a_he_id);
            let b_he_id = a_he.next_id;
            let b_he = self.halfedge_topo.halfedge(b_he_id);
            let c_he_id = b_he.next_id;
            let c_he = self.halfedge_topo.halfedge(c_he_id);

            if c_he.next_id == a_he_id {
                // remaining face is a triangle;
                break;
            }

            let can_triangulate = skip_checks || {
                let a_pt = &self.halfedge_topo.vert(a_he.origin_id).data;
                let b_pt = &self.halfedge_topo.vert(b_he.origin_id).data;
                let c_pt = &self.halfedge_topo.vert(c_he.origin_id).data;

                let test_plane = face_plane.perpendicular_plane_containing_points(a_pt, c_pt);
                let b_classify = b_pt.classify_by(&test_plane);
                let t_classify = t_pt.classify_by(&test_plane);

                (b_classify != F::zero()) && (t_classify != F::zero()) && (b_classify != t_classify)
            };

            if can_triangulate {
                if let Some(((_, right_he_id), _)) = self.halfedge_topo.split_face(a_he_id, c_he_id) {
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

    /// Triangle soup
    pub fn faces_f32(&self, scale: f32) -> Vec<(Vec<Vec3<f32>>, Vec3<f32>)>
    where
        F: Integer + ToPrimitive + ToBigInt,
    {
        self.halfedge_topo
            .faces()
            .into_iter()
            .map(|(pts, plane)| {
                (
                    pts.into_iter().map(|pt| pt.to_vec3_f32() * scale).collect(),
                    plane.normal_vector_f32(),
                )
            })
            .collect()
    }

    pub fn as_facelist(&self) -> (Vec<Point3D<F>>, Vec<Vec<usize>>)
    where
        F: Integer + ToPrimitive + ToBigInt,
    {
        self.halfedge_topo.as_facelist()
    }

    pub fn as_facelist_f64_scaled(&self, scale: f64) -> (Vec<Vec3<f64>>, Vec<Vec<usize>>)
    where
        F: Integer + ToPrimitive + ToBigInt,
    {
        let (verts, faces) = self.halfedge_topo.as_facelist();
        let verts_f64 = verts.into_iter().map(|pt| pt.to_vec3_f64() * scale).collect();
        (verts_f64, faces)
    }

    pub fn as_facelist_f32_scaled(&self, scale: f32) -> (Vec<Vec3<f32>>, Vec<Vec<usize>>)
    where
        F: Integer + ToPrimitive + ToBigInt,
    {
        let (verts, faces) = self.halfedge_topo.as_facelist();
        let verts_f32 = verts
            .into_iter()
            .map(|pt| {
                let [x, y, z] = pt.to_vec3_f64().coefs;
                Vec3::new([x as f32, y as f32, z as f32]) * scale
            })
            .collect();
        (verts_f32, faces)
    }

    pub fn facelist_as_obj_str_scaled(&self, scale: f64) -> String
    where
        F: Integer + ToPrimitive + ToBigInt,
    {
        self.halfedge_topo.facelist_as_obj_string(|pt| {
            let [x, y, z] = (pt.to_vec3_f64() * scale).coefs;
            format!("v {:.15} {:.15} {:.15}", x, z, -y)
        })
    }

    pub fn save_to_obj_y_up(&self, save_dir: &str, filename: &str, scale: f64) -> Result<()>
    where
        F: Integer + ToPrimitive + ToBigInt,
    {
        let res = self.halfedge_topo.save_facelist_to_obj(save_dir, filename, |pt| {
            let [x, y, z] = (pt.to_vec3_f64() * scale).coefs;
            format!("v {:.15} {:.15} {:.15}", x, z, -y)
        });
        res
    }

    // from halfedge_mesh

    pub fn interior_edges(&self) -> Vec<([Point3D<F>; 2], [Plane3D<F>; 2])> {
        self.halfedge_topo.interior_edges()
    }
}
