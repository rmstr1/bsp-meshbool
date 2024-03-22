use super::brushes_2d;
use crate::bsp::BspTree2D;
use crate::consts::R_BB;
use crate::primitives::Line2D;
use crate::trait_aliases::Field;
use gmath::vec2;
use num_integer::Integer;

/// NOTE: profiles extend in the top right quadrant.

#[derive(Copy, Clone, Debug, Default)]
pub struct Beveled {
    pub bevel_x: i128,
    pub bevel_y: i128,
}

#[derive(Copy, Clone, Debug, Default)]
pub struct Stepped {
    pub n_steps: usize,
}

#[derive(Copy, Clone, Debug, Default)]
pub struct Concave {
    pub segment_count: usize,
}

#[derive(Copy, Clone, Debug, Default)]
pub struct Convex {
    pub segment_count: usize,
}

#[derive(Copy, Clone, Debug, Default)]
pub struct ConcaveElliptic {
    pub segment_count: usize,
}

#[derive(Copy, Clone, Debug, Default)]
pub struct ConvexElliptic {
    pub segment_count: usize,
}

#[derive(Copy, Clone, Debug, Default)]
pub struct CymaRecta {
    pub segment_count: usize,
}

#[derive(Copy, Clone, Debug, Default)]
pub struct CymaReversa {
    pub segment_count: usize,
}

#[derive(Copy, Clone, Debug, Default)]
pub struct CircularBead {
    pub segment_count: usize,
}

#[derive(Copy, Clone, Debug, Default)]
pub struct EllipticBead {
    pub segment_count: usize,
}

#[derive(Copy, Clone, Debug, Default)]
pub enum ProfileVariant {
    #[default]
    Square,
    Triangle,
    Beveled(Beveled),
    Stepped(Stepped),
    Convex(Convex),
    Concave(Concave),
    ConvexElliptic(ConvexElliptic),
    ConcaveElliptic(ConcaveElliptic),
    CymaRecta(CymaRecta),
    CymaReversa(CymaReversa),
    CircularBead(CircularBead),
    EllipticBead(EllipticBead),
}

/// NOTE: profiles extend in the top right quadrant.
impl ProfileVariant {
    pub fn beveled<F>(&self, bevel_x: i128, bevel_y: i128) -> Self {
        Self::Beveled(Beveled { bevel_x, bevel_y })
    }

    pub fn stepped<F>(&self, n_steps: usize) -> Self {
        Self::Stepped(Stepped { n_steps })
    }

    pub fn concave<F>(&self, segment_count: usize) -> Self {
        Self::Concave(Concave { segment_count })
    }

    pub fn convex<F>(&self, segment_count: usize) -> Self {
        Self::Convex(Convex { segment_count })
    }

    pub fn concave_elliptic<F>(&self, segment_count: usize) -> Self {
        Self::ConcaveElliptic(ConcaveElliptic { segment_count })
    }

    pub fn convex_elliptic<F>(&self, segment_count: usize) -> Self {
        Self::ConvexElliptic(ConvexElliptic { segment_count })
    }

    pub fn cyma_recta<F>(&self, segment_count: usize) -> Self {
        Self::CymaRecta(CymaRecta { segment_count })
    }

    pub fn cyma_reversa<F>(&self, segment_count: usize) -> Self {
        Self::CymaReversa(CymaReversa { segment_count })
    }

    pub fn circular_bead<F>(&self, segment_count: usize) -> Self {
        Self::CircularBead(CircularBead { segment_count })
    }

    pub fn elliptic_bead<F>(&self, segment_count: usize) -> Self {
        Self::EllipticBead(EllipticBead { segment_count })
    }

    pub fn build<F>(&self, width: i128, height: i128, invert_x: bool, invert_y: bool) -> BspTree2D<F>
    where
        F: Field + Integer + From<i128>,
    {
        let mut bsp = match self {
            Self::Square => square_tr(width, height, R_BB),
            Self::Triangle => triangle_tr(width, height, R_BB),
            Self::Beveled(inner) => inner.build(width, height),
            Self::Stepped(inner) => inner.build(width, height),
            Self::Convex(inner) => inner.build(width, height),
            Self::Concave(inner) => inner.build(width, height),
            Self::ConvexElliptic(inner) => inner.build(width, height),
            Self::ConcaveElliptic(inner) => inner.build(width, height),
            Self::CymaRecta(inner) => inner.build(width, height),
            Self::CymaReversa(inner) => inner.build(width, height),
            Self::CircularBead(inner) => inner.build(width, height),
            Self::EllipticBead(inner) => inner.build(width, height),
        };
        if invert_x {
            bsp.mirror_x();
            bsp.translate([width, 0]);
        }
        if invert_y {
            bsp.mirror_y();
            bsp.translate([0, height]);
        }
        bsp
    }
}

#[derive(Copy, Clone, Debug, Default)]
pub struct Profile {
    pub width: i128,
    pub height: i128,
    pub invert_x: bool,
    pub invert_y: bool,
    pub variant: ProfileVariant,
}

impl Profile {
    pub fn build<F>(&self) -> BspTree2D<F>
    where
        F: Field + Integer + From<i128>,
    {
        self.variant
            .build(self.width, self.height, self.invert_x, self.invert_y)
    }
}

pub fn square_tr<F>(width: i128, height: i128, r_bb: i128) -> BspTree2D<F>
where
    F: Field + Integer + From<i128>,
{
    BspTree2D::from_i128_verts(
        [vec2(0, 0), vec2(width, 0), vec2(width, height), vec2(0, height)].into_iter(),
        F::from(r_bb),
    )
}

pub fn triangle_tr<F>(width: i128, height: i128, r_bb: i128) -> BspTree2D<F>
where
    F: Field + Integer + From<i128>,
{
    BspTree2D::from_i128_verts([vec2(0, 0), vec2(width, 0), vec2(0, height)].into_iter(), F::from(r_bb))
}

impl Beveled {
    pub fn build<F>(&self, width: i128, height: i128) -> BspTree2D<F>
    where
        F: Field + Integer + From<i128>,
    {
        let mut base = square_tr(width, height, R_BB);
        base.cut(Line2D::from_p_q(
            vec2(F::from(width - self.bevel_x), F::from(height)),
            vec2(F::from(width), F::from(height - self.bevel_y)),
        ));
        base
    }
}

impl Stepped {
    pub fn build<F>(&self, width: i128, height: i128) -> BspTree2D<F>
    where
        F: Field + Integer + From<i128>,
    {
        assert!(self.n_steps > 0);
        let mut points = vec![vec2(0, 0), vec2(width, 0)];
        let dx = width / self.n_steps as i128;
        let dy = height / self.n_steps as i128;
        for index in 0..(self.n_steps - 1) {
            points.push(vec2(width - dx * index as i128, dy * (index as i128 + 1)));
            points.push(vec2(width - dx * (index as i128 + 1) as i128, dy * (index as i128 + 1)));
        }
        // last step must align with x=0; y=height exactly..
        points.push(vec2(width - dx * (self.n_steps as i128 - 1), height));
        points.push(vec2(0, height));

        BspTree2D::from_i128_verts(points.into_iter(), F::from(R_BB))
    }
}

impl Convex {
    pub fn build<F>(&self, width: i128, height: i128) -> BspTree2D<F>
    where
        F: Field + Integer + From<i128>,
    {
        let mut base = triangle_tr::<F>(width, height, R_BB);
        let circle_segment = brushes_2d::aa_circle_segment::<F>(
            vec2(width as f64, 0.0),
            vec2(0.0, height as f64),
            self.segment_count,
            R_BB,
        );
        base.union(circle_segment);
        base
    }
}

impl Concave {
    pub fn build<F>(&self, width: i128, height: i128) -> BspTree2D<F>
    where
        F: Field + Integer + From<i128>,
    {
        let mut base = triangle_tr::<F>(width, height, R_BB);
        let mut circle_segment = brushes_2d::aa_circle_segment::<F>(
            vec2(width as f64, 0.0),
            vec2(0.0, height as f64),
            self.segment_count,
            R_BB,
        );
        circle_segment.mirror_x();
        circle_segment.mirror_y();
        circle_segment.translate([width, height]);

        base.subtract(circle_segment);
        base
    }
}

impl CymaRecta {
    pub fn build<F>(&self, width: i128, height: i128) -> BspTree2D<F>
    where
        F: Field + Integer + From<i128>,
    {
        let a_width = width / 2;
        let a_height = height / 2;

        let b_width = width - a_width;
        let b_height = height - a_height;

        let mut base = square_tr(b_width, a_height, R_BB);

        let mut a = Concave {
            segment_count: self.segment_count,
        }
        .build(a_width, a_height);
        a.translate([b_width, 0]);

        let mut b = Convex {
            segment_count: self.segment_count,
        }
        .build(b_width, b_height);
        b.translate([0, a_height]);

        base.union(a);
        base.union(b);

        // reconstruct because otherwise boundary recontstruction of 3d mesh fails after some boolean ops with extruded profile...
        // TODO: investigate...
        base.reconstruct(F::from(R_BB))
    }
}

impl CymaReversa {
    pub fn build<F>(&self, width: i128, height: i128) -> BspTree2D<F>
    where
        F: Field + Integer + From<i128>,
    {
        let a_width = width / 2;
        let a_height = height / 2;

        let b_width = width - a_width;
        let b_height = height - a_height;

        let mut base = square_tr(b_width, a_height, R_BB);

        let mut a = Convex {
            segment_count: self.segment_count,
        }
        .build(a_width, a_height);
        a.translate([b_width, 0]);

        let mut b = Concave {
            segment_count: self.segment_count,
        }
        .build(b_width, b_height);
        b.translate([0, a_height]);

        base.union(a);
        base.union(b);

        base.reconstruct(F::from(R_BB))
    }
}

impl ConvexElliptic {
    pub fn build<F>(&self, width: i128, height: i128) -> BspTree2D<F>
    where
        F: Field + Integer + From<i128>,
    {
        brushes_2d::aa_quarter_ellipsis::<F>(vec2(0.0, 0.0), width as f64, height as f64, self.segment_count, R_BB)
    }
}

impl ConcaveElliptic {
    pub fn build<F>(&self, width: i128, height: i128) -> BspTree2D<F>
    where
        F: Field + Integer + From<i128>,
    {
        let mut base = square_tr::<F>(width, height, R_BB);
        let mut ellipsis =
            brushes_2d::aa_quarter_ellipsis::<F>(vec2(0.0, 0.0), width as f64, height as f64, self.segment_count, R_BB);
        ellipsis.mirror_x();
        ellipsis.mirror_y();
        ellipsis.translate([width, height]);

        base.subtract(ellipsis);
        base
    }
}

impl CircularBead {
    pub fn build<F>(&self, width: i128, height: i128) -> BspTree2D<F>
    where
        F: Field + Integer + From<i128>,
    {
        brushes_2d::circle_segment_from_sagitta::<F>(
            vec2(0.0, 0.0),
            vec2(0.0, height as f64),
            width as f64,
            self.segment_count,
            R_BB,
        )
    }
}

impl EllipticBead {
    pub fn build<F>(&self, width: i128, height: i128) -> BspTree2D<F>
    where
        F: Field + Integer + From<i128>,
    {
        brushes_2d::base_centered_half_ellipsis::<F>(width as f64, height as f64, self.segment_count, R_BB)
    }
}
