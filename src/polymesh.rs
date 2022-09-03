use crate::convex_shape::ConvexShape;
use crate::hom_point::{self, HomPoint};
use crate::plane::Plane;
use crate::vec3::Vec3;
use num_traits::{AsPrimitive, PrimInt, Signed};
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

    pub fn add_single_convex_shape<F>(&mut self, shape: &ConvexShape<F>)
    where
        F: PrimInt + Signed + AsPrimitive<f64> + core::fmt::Debug,
    {
        let shape_center = shape.calc_center_f64();
        for (plane_id, face_polygon) in shape.get_face_polygons() {
            self.add_face(*shape.plane(plane_id), face_polygon.hom_points(), shape_center, true);
        }
    }

    pub fn add_face<F>(
        &mut self,
        face: Plane<F>,
        mut points: Vec<HomPoint<F>>,
        shape_center: Vec3<f64>,
        facing_out: bool,
    ) where
        F: PrimInt + Signed + AsPrimitive<f64>,
    {
        // dedup because poiunt might be inserted into some face twice
        // because of how more than 4 faces intersecting the same point is handled in the convex shape datastructure
        points.sort_by_key(|pt| (pt.x, pt.y, pt.z, pt.w));
        points.dedup();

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
        if !facing_out {
            // if !facing_out the face faces towards the shape_center and the normal has to be flipped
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
