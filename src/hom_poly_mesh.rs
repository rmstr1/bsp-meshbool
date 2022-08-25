use crate::hom_point::HomPoint;

type PointIndex = usize;

/// point in homogenous coordinates
#[derive(Clone, Debug, Default)]
pub struct HomPolyMesh {
    pub vertices: Vec<HomPoint>,
    pub edges: Vec<Vec<PointIndex>>,
}
