use crate::convex_shape::ConvexShape;
use crate::hom_point::HomPoint;
use crate::plane::Plane;
use crate::vec3::Vec3;
use std::collections::HashMap;
use std::fs;
use std::io::{Result, Write};

type VertIndex = usize;

#[derive(Clone, Debug)]
pub struct PolyMesh {
    vertices: Vec<Vec3<f64>>,
    normals: Vec<Vec3<f64>>,
    faces: Vec<Vec<VertIndex>>,
}

impl PolyMesh {
    pub fn new() -> PolyMesh {
        PolyMesh {
            vertices: Vec::new(),
            normals: Vec::new(),
            faces: Vec::new(),
        }
    }

    pub fn new_test() -> PolyMesh {
        PolyMesh {
            vertices: vec![
                Vec3::new(1.0, 0.0, 0.0),
                Vec3::new(0.0, 1.0, 0.0),
                Vec3::new(0.0, 0.0, 1.0),
            ],
            normals: vec![
                Vec3::new(1.0, 1.0, 1.0),
                Vec3::new(1.0, 1.0, 1.0),
                Vec3::new(1.0, 1.0, 1.0),
            ],
            faces: vec![vec![0, 1, 2]],
        }
    }

    pub fn add_shape(&mut self, shape: &ConvexShape) {
        let mut planes = HashMap::new();
        for (point, point_planes) in shape.points().iter() {
            planes
                .entry(point_planes.0)
                .and_modify(|points: &mut Vec<_>| points.push(*point))
                .or_insert(vec![*point]);
            planes
                .entry(point_planes.1)
                .and_modify(|points: &mut Vec<_>| points.push(*point))
                .or_insert(vec![*point]);
            planes
                .entry(point_planes.2)
                .and_modify(|points: &mut Vec<_>| points.push(*point))
                .or_insert(vec![*point]);
        }
        for (plane_id, points) in planes.into_iter() {
            self.add_face(*shape.plane(plane_id), points);
        }
    }

    pub fn add_face(&mut self, plane: Plane, points: Vec<HomPoint>) {
        let base_index = self.vertices.len();
        let n_points = points.len();

        if n_points < 3 {
            return;
        }

        let normal = Vec3::new(plane.a as f64, plane.b as f64, plane.c as f64).normalize();

        let mut verts: Vec<_> = points
            .into_iter()
            .map(|pt| Vec3::new(pt.x as f64, pt.y as f64, pt.z as f64) / pt.w as f64)
            .collect();
        verts.sort_by(|a, b| a.x.total_cmp(&b.x).then(a.y.total_cmp(&b.y)).then(a.z.total_cmp(&b.z)));

        self.vertices.extend(&verts);
        self.normals.extend(&vec![normal; n_points]);
        for (tri_offset, verts) in verts.windows(3).enumerate() {
            let fi = base_index + tri_offset;
            let tri_normal = (verts[1] - verts[0]).cross(verts[2] - verts[0]);
            if tri_normal.dot(normal) >= 0.0 {
                self.faces.push(vec![fi, fi + 1, fi + 2]);
            } else {
                // flip triangle oriaentation to align with surface normal
                self.faces.push(vec![fi, fi + 2, fi + 1]);
            }
        }
    }

    pub fn save_obj(&self, save_dir: &str, filename: &str) -> Result<()> {
        fs::create_dir_all(save_dir)?;
        let path = std::path::Path::new(save_dir).join(&filename).with_extension("obj");
        let mut file = std::fs::File::create(path)?;
        for v in self.vertices.iter() {
            writeln!(file, "v {:.15} {:.15} {:.15}", v.x, v.y, v.z)?;
        }
        for vn in self.normals.iter() {
            writeln!(file, "vn {:.15} {:.15} {:.15}", vn.x, vn.y, vn.z)?;
        }
        for f in self.faces.iter() {
            writeln!(
                file,
                "f {}",
                f.iter()
                    .map(|pt| (pt + 1).to_string() + "//" + &(pt + 1).to_string())
                    .collect::<Vec<_>>()
                    .join(" ")
            )?;
        }
        Ok(())
    }
}
