use crate::bsp_tree::{BspTree, OuterFace};
use crate::plane::Plane;
use crate::point::Point;
use gmath::vec3::Vec3;
use num_traits::{AsPrimitive, PrimInt, Signed};
use std::collections::HashSet;
use std::fs;
use std::io::{Result, Write};

type VertIndex = usize;

#[derive(Clone, Debug)]
pub struct PolyMesh {
    vertices: Vec<Vec3<f64>>,
    faces: Vec<Vec<VertIndex>>,
}

impl PolyMesh {
    pub fn new() -> PolyMesh {
        PolyMesh {
            vertices: Vec::new(),
            faces: Vec::new(),
        }
    }

    pub fn add_face<F>(&mut self, face: Plane<F>, points: HashSet<Point<F>>, shape_center: Vec3<f64>)
    where
        F: PrimInt + Signed + AsPrimitive<f64> + std::hash::Hash,
    {
        // abort if face is degenerate
        let n_points = points.len();
        if n_points < 3 {
            return;
        }

        let base_index = self.vertices.len();

        let mut verts: Vec<_> = points
            .into_iter()
            .map(|pt| Vec3::new([pt.x.as_(), pt.y.as_(), pt.z.as_()]) / pt.w.as_())
            .collect();

        let face_center = verts.iter().fold(Vec3::new([0.0, 0.0, 0.0]), |acc, v| acc + *v) / verts.len() as f64;
        let v_zero = (verts[0] - face_center).normalize();

        // ---- face normal adjustments; TODO: move this out of this function
        //let face_normal = face.normal();
        let mut face_normal_vec3 = Vec3::new([face.a.as_(), face.b.as_(), face.c.as_()]).normalize();
        if face_normal_vec3.dot(verts[0] - shape_center) < 0.0 {
            // if !face_normal_vec3 faces inside the shape, flip it
            face_normal_vec3 = face_normal_vec3 * -1.0;
        }
        // -----

        let angle_fn = move |v| v_zero.cross(v).dot(face_normal_vec3).atan2(v_zero.dot(v));

        // TODO: performance?
        verts.sort_by(|a, b| {
            angle_fn((*a - face_center).normalize()).total_cmp(&angle_fn((*b - face_center).normalize()))
        });

        self.vertices.extend(&verts);
        self.faces.push((base_index..base_index + verts.len()).collect());

        // TODO: triangulate / triangulate with minimum edge length??
        //for tri_offset in 0..=(verts.len() - 3) {
        //    let fi = base_index + tri_offset;
        //    self.faces.push(vec![base_index, fi + 1, fi + 2]);
        //}
    }

    pub fn from_bsp_tree<F>(tree: &BspTree<F>) -> PolyMesh
    where
        F: PrimInt + Signed + AsPrimitive<f64> + core::fmt::Debug + std::hash::Hash,
    {
        let mut polymesh = PolyMesh::new();

        let outer_faces = tree.outer_faces();

        for face in outer_faces {
            polymesh.add_face(face.plane, face.points, face.shape_center);
        }

        polymesh
    }

    pub fn save_to_obj(&self, save_dir: &str, filename: &str) -> Result<()> {
        fs::create_dir_all(save_dir)?;
        let path = std::path::Path::new(save_dir).join(&filename).with_extension("obj");
        let mut file = std::fs::File::create(path)?;
        for v in self.vertices.iter() {
            writeln!(file, "v {:.15} {:.15} {:.15}", v.x(), v.y(), v.z())?;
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
