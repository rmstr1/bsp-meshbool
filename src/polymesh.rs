use crate::adjacency::AdjacencyPointMap;
use crate::bsp_tree::BspTree;
use crate::convex_shape::ConvexShape;
use crate::plane::Plane;
use crate::point::Point;
use crate::vec3::Vec3;
use num_traits::{AsPrimitive, PrimInt, Signed};
use std::collections::HashMap;
use std::collections::{BTreeMap, BTreeSet};
use std::fs;
use std::io::{Result, Write};

type VertIndex = usize;

#[derive(Clone, Debug)]
pub struct PolyMesh {
    vertices: Vec<Vec3<f64>>,
    faces: Vec<Vec<VertIndex>>,
}

struct OuterFace<F>
where
    F: PrimInt + Signed + AsPrimitive<f64> + core::fmt::Debug + std::hash::Hash,
{
    plane_id: usize,
    plane: Plane<F>,
    points: BTreeSet<Point<F>>,
    adjacency: AdjacencyPointMap<F>,
    face_polygon: ConvexShape<F>,
    shape_center: Vec3<f64>,
}

impl<F> OuterFace<F>
where
    F: PrimInt + Signed + AsPrimitive<f64> + core::fmt::Debug + std::hash::Hash,
{
    fn new(
        plane_id: usize,
        plane: Plane<F>,
        points: BTreeSet<Point<F>>,
        adjacency: AdjacencyPointMap<F>,
        face_polygon: ConvexShape<F>,
        shape_center: Vec3<f64>,
    ) -> OuterFace<F> {
        OuterFace {
            plane_id,
            plane,
            points,
            adjacency,
            face_polygon,
            shape_center,
        }
    }
}

impl PolyMesh {
    pub fn new() -> PolyMesh {
        PolyMesh {
            vertices: Vec::new(),
            faces: Vec::new(),
        }
    }

    pub fn add_face<F>(&mut self, face: Plane<F>, points: BTreeSet<Point<F>>, shape_center: Vec3<f64>)
    where
        F: PrimInt + Signed + AsPrimitive<f64> + std::hash::Hash,
    {
        // dedup because poiunt might be inserted into some face twice
        // because of how more than 4 faces intersecting the same point is handled in the convex shape datastructure

        // abort if face is degenerate
        let n_points = points.len();
        if n_points < 3 {
            return;
        }

        let base_index = self.vertices.len();

        let mut verts: Vec<_> = points
            .into_iter()
            .map(|pt| Vec3::new(pt.x.as_(), pt.y.as_(), pt.z.as_()) / pt.w.as_())
            .collect();

        let face_center = verts.iter().fold(Vec3::new(0.0, 0.0, 0.0), |acc, v| acc + *v) / verts.len().as_();
        let v_zero = (verts[0] - face_center).normalize();

        // ---- face normal adjustments; TODO: move this out of this function
        let mut face_normal = Vec3::new(face.a.as_(), face.b.as_(), face.c.as_()).normalize();
        if face_normal.dot(verts[0] - shape_center) < 0.0 {
            // if !face_normal faces inside the shape, flip it
            face_normal = face_normal * -1.0;
        }
        // -----

        let angle_fn = move |v| v_zero.cross(v).dot(face_normal).atan2(v_zero.dot(v));

        // TODO: performance?
        verts.sort_by(|a, b| {
            angle_fn((*a - face_center).normalize()).total_cmp(&angle_fn((*b - face_center).normalize()))
        });

        self.vertices.extend(&verts);
        self.faces.push((base_index..base_index + verts.len()).collect());
        // TODO: triangulate / triangulatw with minimum edge length??
        //for tri_offset in 0..=(verts.len() - 3) {
        //    // TODO: minimum weight triangulation?
        //    let fi = base_index + tri_offset;
        //    self.faces.push(vec![base_index, fi + 1, fi + 2]);
        //}
    }

    pub fn from_bsp_tree<F>(tree: &BspTree<F>) -> PolyMesh
    where
        F: PrimInt + Signed + AsPrimitive<f64> + core::fmt::Debug + std::hash::Hash,
    {
        let mut polymesh = PolyMesh::new();

        let leaf_shapes_cache: HashMap<_, _> = tree.iter_leafs_with_shapes().collect();
        let mut outer_faces = Vec::<OuterFace<F>>::new();

        // collect all  polygons
        for (is_inside, sibling_mapping, shape) in tree.iter_leafs_with_sibling_mapping_and_shapes() {
            let shape_center = shape.calc_center_f64();

            for (plane_id, face_polygon) in shape.get_face_polygons() {
                if plane_id < tree.bounding_shape().n_planes() {
                    // extra checks for planes that are part of the bounding shape since they are not inserted into the sibling_mapping.
                    if is_inside {
                        outer_faces.push(OuterFace::new(
                            plane_id,
                            *shape.plane(plane_id),
                            BTreeSet::from_iter(face_polygon.points()),
                            AdjacencyPointMap::from_shape(&face_polygon),
                            face_polygon,
                            shape_center,
                        ));
                    }
                } else {
                    let sibling_index = sibling_mapping[&plane_id];
                    if is_inside {
                        // all leafs in the sibling tree that contain this face must be at the other side (in->out or out->in) of the currently tested shape
                        for sibling_leaf_shape in tree.iter_subtree_at(sibling_index).filter_map(|node_id| {
                            // filter all nodes that are leafs, contain the plane[plane_id] and intersect the currently tested face
                            leaf_shapes_cache.get(&node_id).and_then(|shape| {
                                if tree.node(node_id).unwrap().is_leaf_outside() && shape.contains_plane_id(plane_id) {
                                    Some(shape)
                                } else {
                                    None
                                }
                            })
                        }) {
                            // cut face polygon against sibling leaf polygons in same plane and add the resulting polygons.
                            let other_polygon = sibling_leaf_shape.get_face_polygon_from_plane_index(plane_id).unwrap();
                            if let Some(cut_face) = face_polygon.cut_by_polygon_on_plane(&other_polygon, plane_id) {
                                outer_faces.push(OuterFace::new(
                                    plane_id,
                                    *shape.plane(plane_id),
                                    BTreeSet::from_iter(cut_face.points()),
                                    AdjacencyPointMap::from_shape(&cut_face),
                                    cut_face,
                                    shape_center,
                                ))
                            }
                        }
                    }
                }
            }
        }

        //let mut pt_mapping = Vec::<(Point<F>, Vec<(_, _)>, Vec3<f64>)>::new();
        //for (plane, points, center) in outer_faces.iter() {
        //    for point in points {
        //        if let Some(entry) = pt_mapping.iter_mut().find(|&&mut (p, _, _)| p == *point) {
        //            entry.1.push((*plane, points.clone()));
        //        } else {
        //            pt_mapping.push((*point, vec![(*plane, points.clone())], *center));
        //        }
        //    }
        //}

        let mut pt_mapping = BTreeMap::new();
        for face in outer_faces.iter() {
            for point in face.points.iter() {
                pt_mapping
                    .entry(*point)
                    .and_modify(|entry: &mut (Vec<(_, _, _)>, _)| {
                        entry
                            .0
                            .push((face.plane, face.points.clone(), face.adjacency.neighbors(point).clone()));
                    })
                    .or_insert((
                        vec![(face.plane, face.points.clone(), face.adjacency.neighbors(point).clone())],
                        face.shape_center,
                    ));
            }
        }

        // remove inner points

        // TODO: repeat until no new points in rm points
        let mut hole_filling_polys = Vec::new();
        let rm_points: BTreeSet<_> = pt_mapping
            .into_iter()
            .filter_map(|(point, (planes, center))| {
                //if planes.len() == 2 {
                //    // since both planes are convex this point is redundant and can be removed
                //    return Some(point);
                //}
                //return None;

                let (first_plane, _, _) = planes.first()?;
                if planes.iter().all(|(plane, _values, _neighbours)| plane == first_plane) {
                    // try to get one point for each pair of planes that this point is part of
                    // (should be at most one for each pair) and add those as a new polygon
                    // to fill the hole left by removing this point
                    let new_poly_points: BTreeSet<_> = planes
                        .iter()
                        .map(|(_plane, values, _neighbours)| values)
                        .enumerate()
                        .flat_map(|(index_a, a)| {
                            planes
                                .iter()
                                .map(|(_plane, values, _neighbours)| values)
                                .skip(index_a + 1)
                                .map(move |b| (a, b))
                        }) // all upper triangel tuples: (a, b, c, d) => (a, b) (a, c), (a, d), (b, c), (b, d), (c, d)
                        //.filter_map(|(a, b)| a.intersection(b).filter(|p| **p != point).next().copied()) // one point commont o the two planes that is not the current point
                        .flat_map(|(a, b)| a.intersection(b).filter(|p| **p != point).copied()) // one point commont o the two planes that is not the current point
                        .collect();
                    //dbg!(&planes);
                    //dbg!(&new_poly_points);
                    //dbg!(&point);
                    //dbg!(new_poly_points.len(), planes.len());
                    //dbg!("=============");
                    if new_poly_points.len() != planes.len() {
                        return None;
                    }
                    assert!(new_poly_points.len() == planes.len());
                    hole_filling_polys.push((*first_plane, new_poly_points, center));
                    // invalidate point
                    Some(point)
                } else {
                    None
                }
            })
            //.take(1)
            .collect();
        dbg!(rm_points.len());

        for mut face in outer_faces {
            face.points.retain(|point| !rm_points.contains(point));
            polymesh.add_face(face.plane, face.points, face.shape_center);
        }

        for (plane, mut points, center) in hole_filling_polys {
            points.retain(|point| !rm_points.contains(point));
            polymesh.add_face(plane, points, center);
        }

        //-----

        polymesh
    }

    pub fn save_to_obj(&self, save_dir: &str, filename: &str) -> Result<()> {
        fs::create_dir_all(save_dir)?;
        let path = std::path::Path::new(save_dir).join(&filename).with_extension("obj");
        let mut file = std::fs::File::create(path)?;
        for v in self.vertices.iter() {
            writeln!(file, "v {:.15} {:.15} {:.15}", v.x, v.y, v.z)?;
        }
        for f in self.faces.iter() {
            writeln!(
                file,
                "f {}",
                f.iter().map(|pt| (pt + 1).to_string()).collect::<Vec<_>>().join(" ")
            )?;
        }
        Ok(())
    }
}
