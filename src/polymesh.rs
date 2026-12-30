use crate::bsp::BspTree;
use crate::halfedge::{Face, HalfEdgeTopologyBuilder, HalfedgeTopology, twin_id};
use crate::primitives::{Plane3D, Point3D};
use crate::trait_aliases::OrderedField;
use clifmath::Vec3;
use num_bigint::ToBigInt;
use num_integer::Integer;
use num_traits::ToPrimitive;
use std::collections::{BTreeMap, BTreeSet};
use std::io::{Result, Write};

pub struct PolyMeshBuilder<F> {
    pub builder: HalfEdgeTopologyBuilder<Point3D<F>, Plane3D<F>>,
    vertex_reverse_mapping: BTreeMap<Point3D<F>, usize>,
}

impl<F> PolyMeshBuilder<F>
where
    F: OrderedField,
{
    pub fn new() -> Self {
        Self {
            builder: HalfEdgeTopologyBuilder::new(),
            vertex_reverse_mapping: BTreeMap::new(),
        }
    }

    pub fn add_face(&mut self, face: Plane3D<F>, points: BTreeSet<Point3D<F>>)
    where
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

        // find a point inside polygon if it is non-degenerate
        let center_point = proj_verts.iter().skip(2).find_map(|test_pt| {
            let f = Plane3D {
                inner: colinearity_test_line.wedge(test_pt.inner.clone()),
            };
            if f.is_degenerate() {
                None
            } else {
                let w0 = proj_verts[0].inner.w().clone();
                let w1 = proj_verts[1].inner.w().clone();
                let w2 = test_pt.inner.w().clone();
                Some(Point3D {
                    inner: proj_verts[0].inner.clone() * w1.clone() * w2.clone()
                        + proj_verts[1].inner.clone() * w0.clone() * w2.clone()
                        + test_pt.inner.clone() * w0.clone() * w1.clone(),
                })
            }
        });

        if center_point.is_none() {
            println!("colinear face not inserted");
            return;
        }
        let center_point = center_point.unwrap();

        let face_normal = face.normal_direction();

        if face_normal == Vec3::zero() {
            println!("zero face_normal; face not inserted");
            return;
        }

        let (reference_axis, _) = center_point.inner.clone().direction_to(proj_verts[0].inner.clone());

        // sort by cross product: need to separate points into half-planes
        let (mut top_halfplane, mut bottom_halfplane): (Vec<_>, Vec<_>) = proj_verts
            .into_iter()
            .map(|pt| (pt.clone(), center_point.inner.clone().direction_to(pt.inner.clone()).0))
            .partition(|(_pt, dir)| dir.clone().dot(reference_axis.clone()) >= F::zero());

        let comparison_fn = |a_dir: Vec3<F>, b_dir: Vec3<F>| {
            let sign = a_dir.clone().cross(b_dir.clone()).dot(face_normal.clone()).signum();
            if sign > F::zero() {
                std::cmp::Ordering::Less
            } else if sign < F::zero() {
                std::cmp::Ordering::Greater
            } else {
                std::cmp::Ordering::Equal
            }
        };

        top_halfplane.sort_by(|(_a, a_dir), (_b, b_dir)| comparison_fn(a_dir.clone(), b_dir.clone()));
        bottom_halfplane.sort_by(|(_a, a_dir), (_b, b_dir)| comparison_fn(a_dir.clone(), b_dir.clone()));

        let mut verts: Vec<_> = top_halfplane
            .into_iter()
            .chain(bottom_halfplane.into_iter())
            .map(|(pt, _dir)| {
                if let Some(vert_id) = self.vertex_reverse_mapping.get(&pt) {
                    *vert_id
                } else {
                    let vert_id = self.builder.add_vertex(pt.clone());
                    self.vertex_reverse_mapping.insert(pt.clone(), vert_id);
                    vert_id
                }
            })
            .collect();

        // make verts to tris
        let pivot_point_id = verts.pop().unwrap();
        let tris: Vec<_> = verts
            .windows(2)
            .into_iter()
            .filter_map(|window| {
                let b_id = window[0];
                let c_id = window[1];
                Some([pivot_point_id, b_id, c_id])
            })
            .collect();

        for tri in tris.iter() {
            if let Ok(_face_id) = self.builder.add_face(face.clone(), tri) {
                //...
            } else {
                // try reverse order // TODO:there must be a better way
                if let Ok(_face_id) = self.builder.add_face(face.clone(), &[tri[2], tri[1], tri[0]]) {
                    println!("inserted face {:?} in reverse order.", &tri);
                    //...
                } else {
                    println!("failed to add face {:?}", &tri);
                }
            }
        }
    }

    pub fn finalize(self) -> PolyMesh<F> {
        PolyMesh {
            halfedge_topo: self.builder.finalize(),
        }
    }
}

pub struct PolyMesh<F> {
    pub halfedge_topo: HalfedgeTopology<Point3D<F>, Plane3D<F>>,
}

impl<F> PolyMesh<F>
where
    F: OrderedField,
{
    pub fn from_bsp_tree(tree: &BspTree<F, 3>) -> Self
    where
        F: ToPrimitive,
    {
        let mut builder = PolyMeshBuilder::new();
        for face in tree.boundary_polygons(true) {
            builder.add_face(face.hyperplane, face.points);
        }
        builder.finalize()
    }

    /// Does not remove t-shaped connections, therefore mesh generally is not a manifold and cant ba simplified
    pub fn preview_from_bsp_tree(tree: &BspTree<F, 3>) -> Self
    where
        F: ToPrimitive,
    {
        let mut builder = PolyMeshBuilder::new();
        for face in tree.boundary_polygons(false) {
            builder.add_face(face.hyperplane, face.points);
        }
        builder.finalize()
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
                                &fill_face.data.clone(),
                                &vert.data.clone(),
                            );
                        }
                    } else {
                        // all neighbouring faces of the vertex are in one of exactly two differen planes
                        let border_hes: Vec<_> = self
                            .halfedge_topo
                            .iter_vert_outgoing_halfedges(vert_id)
                            .filter(|(he_id, he)| {
                                let twin = self.halfedge_topo.halfedge(twin_id(*he_id));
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
                            self.triangulate_star_shaped_polygon(a_connect_he_id, &a_face_data, &vert.data);
                        }

                        if self.halfedge_topo.iter_halfedge_loop(b_connect_he_id).count() == 2 {
                            self.halfedge_topo.fuse_2_vertex_face(b_face_id);
                        } else {
                            self.triangulate_star_shaped_polygon(b_connect_he_id, &b_face_data, &vert.data);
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
    fn triangulate_star_shaped_polygon(&mut self, mut a_he_id: usize, face_plane: &Plane3D<F>, t_pt: &Point3D<F>) {
        let mut cuts_in_current_loop = 0;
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

                let test_plane = face_plane.perpendicular_plane_containing_points(a_pt, c_pt); // TODO: orientation??
                let b_classify = b_pt.classify_by(&test_plane);
                let t_classify = t_pt.classify_by(&test_plane);

                (b_classify != F::zero()) && (t_classify != F::zero()) && (b_classify != t_classify)
            };

            if can_triangulate {
                if let Some(((_, right_he_id), _)) = self.halfedge_topo.split_face(a_he_id, c_he_id) {
                    cuts_in_current_loop += 1;
                    stopcheck_he_id = right_he_id;
                }
                a_he_id = c_he_id;
            } else {
                a_he_id = b_he_id;
            }

            // prevent endless loop (happens if all remaining verts are colinear; therefore just triangulate the remaining verts.)
            if a_he_id == stopcheck_he_id {
                if cuts_in_current_loop == 0 {
                    skip_checks = true;
                    dbg!("skip_checks");
                }
                cuts_in_current_loop = 0;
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
        let (vert_data, face_list) = self.as_facelist();

        let vertex_data_formatter = |pt: Point3D<F>| {
            let [x, y, z] = (pt.to_vec3_f64() * scale).coefs;
            format!("v {:.15} {:.15} {:.15}", x, z, -y)
        };

        vert_data
            .into_iter()
            .map(|vert| vertex_data_formatter(vert) + "\n")
            .chain(face_list.into_iter().map(|face| {
                "f ".to_string() + &face.iter().map(|pt| (pt + 1).to_string()).collect::<Vec<_>>().join(" ") + "\n"
            }))
            .collect()
    }

    pub fn save_to_obj_y_up(&self, save_dir: &str, filename: &str, scale: f64) -> Result<()>
    where
        F: Integer + ToPrimitive + ToBigInt,
    {
        std::fs::create_dir_all(save_dir)?;
        let path = std::path::Path::new(save_dir).join(&filename).with_extension("obj");
        let mut file = std::fs::File::create(path)?;

        write!(file, "{}", self.facelist_as_obj_str_scaled(scale))?;

        Ok(())
    }

    // from halfedge_mesh

    pub fn interior_edges(&self) -> Vec<([Point3D<F>; 2], [Plane3D<F>; 2])> {
        self.halfedge_topo.interior_edges()
    }
}
