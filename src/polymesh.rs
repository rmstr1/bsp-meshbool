use crate::hom_point::HomPoint;
use crate::plane::Plane;
use crate::vec3::Vec3;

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

    pub fn add_face(&mut self, plane: Plane, points: Vec<HomPoint>) {
        let normal = Vec3::new(plane.a as f64, plane.b as f64, plane.c as f64).normalize();

        let base_index = self.vertices.len();
        self.faces.push((base_index..base_index + points.len()).collect());

        for point in points {
            let vert = Vec3::new(point.x as f64, point.y as f64, point.z as f64) / point.w as f64;
            self.vertices.push(vert);
            self.normals.push(normal);
        }
    }
}
