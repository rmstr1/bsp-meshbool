use super::brushes_2d::circle;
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
    pub r: i128,
    pub n_points: usize,
}

#[derive(Copy, Clone, Debug, Default)]
pub struct Convex {
    pub r: i128,
    pub n_points: usize,
}

#[derive(Copy, Clone, Debug)]
pub enum ProfileVariant {
    Square,
    Triangle,
    Beveled(Beveled),
    Stepped(Stepped),
    Convex(Convex),
    Concave(Concave),
}

impl Default for ProfileVariant {
    fn default() -> Self {
        Self::Square
    }
}

/// NOTE: profiles extend in the top right quadrant.
impl ProfileVariant {
    pub fn build<F>(&self, width: i128, height: i128, invert_y: bool) -> BspTree2D<F>
    where
        F: Field + Integer + From<i128>,
    {
        let mut bsp = match self {
            Self::Square => square_tr(width, height, R_BB),
            Self::Triangle => triangle_tr(width, height, R_BB),
            Self::Beveled(beveled) => beveled.build(width, height),
            Self::Stepped(stepped) => stepped.build(width, height),
            Self::Convex(convex) => convex.build(width, height),
            Self::Concave(concave) => concave.build(width, height),
        };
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
    pub invert_y: bool,
    pub variant: ProfileVariant,
}

impl Profile {
    pub fn build<F>(&self) -> BspTree2D<F>
    where
        F: Field + Integer + From<i128>,
    {
        self.variant.build(self.width, self.height, self.invert_y)
    }
}

pub fn square_tr<F>(width: i128, height: i128, r_bb: i128) -> BspTree2D<F>
where
    F: Field + Integer + From<i128>,
{
    BspTree2D::from_points(
        &[vec2(0, 0), vec2(width, 0), vec2(width, height), vec2(0, height)],
        r_bb,
    )
}

pub fn triangle_tr<F>(width: i128, height: i128, r_bb: i128) -> BspTree2D<F>
where
    F: Field + Integer + From<i128>,
{
    BspTree2D::from_points(&[vec2(0, 0), vec2(width, 0), vec2(0, height)], r_bb)
    //let mut bsp = BspTree2D::from_points(
    //    &[
    //        vec2(-width, -height),
    //        vec2(width, -height),
    //        vec2(width, height),
    //        vec2(-width, height),
    //    ],
    //    r_bb,
    //);
    //bsp.cut(Line2D::from_p_q(
    //    vec2(F::from(width), F::from(0)),
    //    vec2(F::from(0), F::from(-height)),
    //));
    //bsp.cut(Line2D::from_n_and_r0(
    //    vec2(F::from(1), F::from(-1)),
    //    vec2(F::from(width), F::from(0)),
    //));
    //bsp
}

impl Beveled {
    pub fn build<F>(&self, width: i128, height: i128) -> BspTree2D<F>
    where
        F: Field + Integer + From<i128>,
    {
        BspTree2D::from_points(
            &[
                vec2(0, 0),
                vec2(width, 0),
                vec2(width, height - self.bevel_y),
                vec2(width - self.bevel_x, height),
                vec2(0, height),
            ],
            R_BB,
        )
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

        BspTree2D::from_points(&points, R_BB)
    }
}

impl Convex {
    pub fn build<F>(&self, width: i128, height: i128) -> BspTree2D<F>
    where
        F: Field + Integer + From<i128>,
    {
        // TODO: w, h
        let mut base = circle::<F>(vec2(0.0, 0.0), vec2(0.0, 1.0), self.r as f64, self.n_points * 4, R_BB);
        base.cut(Line2D::from_n_and_r0(
            vec2(-F::one(), F::zero()),
            vec2(F::zero(), F::zero()),
        ));
        base.cut(Line2D::from_n_and_r0(
            vec2(F::zero(), -F::one()),
            vec2(F::zero(), F::zero()),
        ));
        base
    }
}

impl Concave {
    pub fn build<F>(&self, width: i128, height: i128) -> BspTree2D<F>
    where
        F: Field + Integer + From<i128>,
    {
        let mut base = square_tr::<F>(width, height, R_BB);
        let circle = circle::<F>(
            vec2(width as f64, height as f64),
            vec2(0.0, 1.0),
            self.r as f64,
            self.n_points * 4,
            R_BB,
        );
        base.subtract(circle);
        base
    }
}
