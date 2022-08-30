use crate::convex_shape::ConvexShape;
use crate::hom_point::HomPoint;
use crate::plane::Plane;
use crate::vec3::Vec3;
use num_traits::{AsPrimitive, PrimInt, Signed};
use std::collections::HashMap;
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

    pub fn new_test() -> PolyMesh {
        PolyMesh {
            vertices: vec![
                Vec3::new(1.0, 0.0, 0.0),
                Vec3::new(0.0, 1.0, 0.0),
                Vec3::new(0.0, 0.0, 1.0),
            ],
            faces: vec![vec![0, 1, 2]],
        }
    }

    pub fn add_shape<F>(&mut self, shape: &ConvexShape<F>)
    where
        F: PrimInt + Signed + AsPrimitive<f64> + core::fmt::Debug,
    {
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
        let shape_center: Vec3<f64> = shape
            .points()
            .iter()
            .map(|(pt, _)| Vec3::new(pt.x.as_(), pt.y.as_(), pt.z.as_()) / pt.w.as_())
            .fold(Vec3::new(0.0, 0.0, 0.0), |acc, v| acc + v)
            / shape.points().len().as_();
        for (plane_id, points) in planes.into_iter() {
            self.add_face(*shape.plane(plane_id), points, shape_center);
        }
    }

    pub fn add_face<F>(&mut self, plane: Plane<F>, mut points: Vec<HomPoint<F>>, shape_center: Vec3<f64>)
    where
        F: PrimInt + Signed + AsPrimitive<f64>,
    {
        // dedup because poiunt might be inserted into some plane twice
        // because of how more than 4 planes intersecting the same point is handled in the convex shape datastructure
        points.sort_by_key(|pt| (pt.x, pt.y, pt.z, pt.w));
        points.dedup();
        let n_points = points.len();
        if n_points < 3 {
            // degenerate triangle
            return;
        }

        //
        let base_index = self.vertices.len();

        let mut verts: Vec<_> = points
            .into_iter()
            .map(|pt| Vec3::new(pt.x.as_(), pt.y.as_(), pt.z.as_()) / pt.w.as_())
            .collect();

        let centroid = verts.iter().fold(Vec3::new(0.0, 0.0, 0.0), |acc, v| acc + *v) / verts.len().as_();
        let v_zero = (verts[0] - centroid).normalize();
        let mut normal = Vec3::new(plane.a.as_(), plane.b.as_(), plane.c.as_()).normalize();

        if normal.dot(verts[0] - shape_center) < 0.0 {
            normal = normal * -1.0;
        }

        let angle_fn = move |v| v_zero.cross(v).dot(normal).atan2(v_zero.dot(v));

        // TODO: performance; get orientation from inner point
        verts.sort_by(|a, b| angle_fn((*a - centroid).normalize()).total_cmp(&angle_fn((*b - centroid).normalize())));

        self.vertices.extend(&verts);
        for tri_offset in 0..=(verts.len() - 3) {
            // TODO: minimum weight triangulation?
            let fi = base_index + tri_offset;
            self.faces.push(vec![base_index, fi + 1, fi + 2]);
        }
    }

    pub fn save_obj(&self, save_dir: &str, filename: &str) -> Result<()> {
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
