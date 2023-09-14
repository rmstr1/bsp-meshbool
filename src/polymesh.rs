use crate::bsp_tree::BspTree;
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

    pub fn add_face<F>(&mut self, face: Plane<F>, points: HashSet<Point<F>>)
    where
        F: PrimInt + Signed + AsPrimitive<f64> + std::hash::Hash,
    {
        // TODO: use something like https://stackoverflow.com/questions/7369710/sorting-polygons-points

        // abort if face is degenerate
        let n_points = points.len();
        if n_points < 3 {
            return;
        }

        let base_index = self.vertices.len();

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

        self.vertices
            .extend(verts_and_angles.iter().map(|(_pt, vert, _angle)| vert));
        self.faces
            .push((base_index..base_index + verts_and_angles.len()).collect());
    }

    pub fn from_bsp_tree<F>(tree: &BspTree<F>) -> PolyMesh
    where
        F: PrimInt + Signed + AsPrimitive<f64> + core::fmt::Debug + std::hash::Hash,
    {
        let mut polymesh = PolyMesh::new();

        let outer_faces = tree.outer_faces();

        for face in outer_faces {
            polymesh.add_face(face.plane, face.points);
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
