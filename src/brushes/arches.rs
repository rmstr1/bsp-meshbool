use super::brushes_2d::{aa_circle_segment, aa_square_base_centered, circle, circle_segment_from_sagitta};
use crate::bsp::BspTree2D;
use crate::consts::R_BB;
use crate::primitives::Line2D;
use crate::trait_aliases::Field;
use gmath::vec2;
use num_integer::Integer;
use num_traits::ToPrimitive;

#[derive(Copy, Clone, Debug, Default)]
pub struct Round {
    pub segment_count: usize,
}

#[derive(Copy, Clone, Debug, Default)]
pub struct Segmental {
    pub arch_height: i128,
    pub segment_count: usize,
}

#[derive(Copy, Clone, Debug, Default)]
pub struct Pointed {
    pub arch_height: i128,
    pub segment_count: usize,
}

#[derive(Copy, Clone, Debug, Default)]
pub struct ThreeCentered {
    pub r_small: i128,
    pub arch_height: i128, // (from 0 to r)
    pub segment_count_large: usize,
    pub segment_count_small: usize,
}

#[derive(Copy, Clone, Debug, Default)]
pub struct FourCentered {
    pub r_small: i128,
    pub arch_height: i128, // (from 0 to r)
    pub three_centered_width: i128,
    pub segment_count_large: usize,
    pub segment_count_small: usize,
}

#[derive(Copy, Clone, Debug, Default)]
pub struct RoundedCorners {
    pub radius: i128,
    pub segment_count: usize,
}

#[derive(Copy, Clone, Debug, Default)]
pub struct Triangular {
    pub arch_height: i128,
}

#[derive(Copy, Clone, Debug, Default)]
pub enum ArchVariant {
    #[default]
    Square,
    Round(Round),
    Segmental(Segmental),
    Pointed(Pointed),
    ThreeCentered(ThreeCentered),
    FourCentered(FourCentered),
    RoundedCorners(RoundedCorners),
    Triangular(Triangular),
}

impl ArchVariant {
    pub fn build<F>(&self, width: i128, height: i128) -> BspTree2D<F>
    where
        F: Field + Integer + From<i128>,
    {
        match self {
            Self::Square => square_arch(width, height, R_BB),
            Self::Round(round) => round_arch(width, height, round.segment_count, R_BB),
            Self::Segmental(segmental) => segmental.build(width, height),
            Self::Pointed(pointed) => pointed.build(width, height),
            Self::ThreeCentered(three_centered) => three_centered.build(width, height),
            Self::FourCentered(four_centered) => four_centered.build(width, height),
            Self::RoundedCorners(rounded) => rounded.build(width, height),
            Self::Triangular(triangular) => triangular.build(width, height),
        }
    }
}

#[derive(Copy, Clone, Debug, Default)]
pub struct Arch {
    pub width: i128,
    pub height: i128,
    pub variant: ArchVariant,
}

impl Arch {
    pub fn build<F>(&self) -> BspTree2D<F>
    where
        F: Field + Integer + From<i128>,
    {
        self.variant.build(self.width, self.height)
    }
}

pub fn square_arch<F>(width: i128, height: i128, r_bb: i128) -> BspTree2D<F>
where
    F: Field + Integer + From<i128>,
{
    aa_square_base_centered(vec2(0, 0), width / 2, height, r_bb)
}

pub fn round_arch<F>(width: i128, height: i128, segment_count: usize, r_bb: i128) -> BspTree2D<F>
where
    F: Field + Integer + From<i128>,
{
    let r = width / 2;
    let mut arch = square_arch(width, height, r_bb);

    let circle = circle(
        vec2(0.0, (height - r).to_f64().unwrap()),
        vec2(0.0, 1.0),
        r.to_f64().unwrap(),
        segment_count * 4,
        r_bb,
    );

    arch.intersect(circle);

    if height > r {
        arch.union(square_arch(width, height - r, r_bb));
    }

    arch
}

impl Segmental {
    pub fn build<F>(&self, width: i128, height: i128) -> BspTree2D<F>
    where
        F: Field + Integer + From<i128>,
    {
        //let radius = match self.arch_param {
        //    ArchParam::Height(arch_height) => (arch_height.pow(2) + width.pow(2)) / (2 * arch_height),
        //    ArchParam::Radius(radius) => radius,
        //};

        if self.arch_height == 0 || self.segment_count == 0 {
            return square_arch(width, height, R_BB);
        }

        if width <= self.arch_height * 2 {
            return round_arch(width, height, self.segment_count, R_BB);
        }

        // TODO: use rational coords??
        // TODO: use formulas derived from  rational basis spline interpolation, e.g.:
        /// interpolated point with interpolation param t: [0.0, 1.0] along circular arc from [-1, 0] to [1, 0], with sagitta(bulge) h.
        //function arcInterpolation(t, h) {
        //    const u = 2 * t - 1;
        //    const denom = 1 + h * h * u * u;
        //    return [u * (1 + h * h) / denom, (h * (1 - u * u)) / denom];
        //}

        // calculate arc angle from arch_height(sagitta) and width(chord)
        let a = vec2((width / 2) as f64, (height - self.arch_height) as f64);
        let b = vec2(-(width / 2) as f64, (height - self.arch_height) as f64);
        let mut arch = circle_segment_from_sagitta(a, b, self.arch_height as f64, self.segment_count * 2, R_BB);

        arch.union(square_arch(width, height - self.arch_height as i128, R_BB));

        arch
    }
}

impl Pointed {
    pub fn build<F>(&self, width: i128, height: i128) -> BspTree2D<F>
    where
        F: Field + Integer + From<i128>,
    {
        // TODO: change to segmental-pointed if arch_height < width/2???

        if width == 0 {
            return square_arch(width, height, R_BB);
        }

        let radius = self.arch_height.pow(2) as f64 / width as f64 + width as f64 / 4.0;
        if radius <= (width / 2) as f64 {
            return round_arch(width, height, self.segment_count, R_BB);
        }

        let a = vec2((width / 2) as f64, (height - self.arch_height) as f64);
        let b = vec2(0.0, height as f64);
        let mut right_arch = aa_circle_segment(a, b, self.segment_count, R_BB);
        right_arch.union(BspTree2D::from_i128_verts(
            [
                vec2(0, height - self.arch_height),
                vec2(width / 2, height - self.arch_height),
                vec2(0, height),
            ]
            .into_iter(),
            F::from(R_BB),
        ));

        let mut left_arch = right_arch.clone();
        left_arch.mirror_x();
        right_arch.union(left_arch);

        right_arch.union(square_arch(width, height - self.arch_height, R_BB));

        right_arch
    }
}

impl ThreeCentered {
    pub fn build<F>(&self, width: i128, height: i128) -> BspTree2D<F>
    where
        F: Field + Integer + From<i128>,
    {
        //assert!(self.arch_height > self.r_small);
        if self.arch_height > width / 2 {
            return round_arch(width, height, self.segment_count_large, R_BB);
        }

        let r_small = self.r_small.min(width / 2).to_f64().unwrap();

        let h = (height).to_f64().unwrap();
        let w = (width).to_f64().unwrap();
        let arch_height_f = (self.arch_height).to_f64().unwrap();

        let left_small_center = vec2(-w / 2.0 + r_small, 0.0);

        let b = vec2(0.0, arch_height_f - r_small);
        let c = (left_small_center + b) / 2.0;

        let bc = left_small_center - b;
        let bc_normal = vec2(-bc.y(), *bc.x());

        let large_center_offset = (c.with_w(1.0).wedge((c + bc_normal).with_w(1.0)))
            .antiwedge(b.with_w(1.0).wedge(vec2(0.0, 0.0).with_w(1.0)))
            .project_to_vec2();

        let large_r = arch_height_f - large_center_offset.y();
        let large_center = vec2(0.0, h - large_r);

        let left_contact_point = large_center_offset + (large_center_offset - left_small_center).normalize() * large_r;
        let large_side_cut_distance = left_contact_point.x().abs();
        // for curve:
        let contact_h = left_contact_point.y() - (h - self.arch_height as f64);
        let small_circle_angle = (left_contact_point.y() / r_small).asin();

        let mut arch = square_arch(width, height - self.arch_height, R_BB);

        let small_circle_l = circle(
            vec2(-w / 2.0 + r_small, h - arch_height_f),
            vec2(0.0, 1.0),
            r_small,
            self.segment_count_small * 4,
            R_BB,
        );

        let mut small_circle_r = small_circle_l.clone();
        small_circle_r.mirror_x();

        let mut large_circle = circle(
            large_center,
            vec2(0.0, 1.0),
            large_r,
            self.segment_count_large * 4,
            R_BB,
        );

        // dont extend large circle to the side where it would shadow the small circles.
        large_circle.cut(Line2D::from_n_and_r0(
            vec2(-F::one(), F::zero()),
            vec2(F::from(-large_side_cut_distance as i128), F::zero()),
        ));
        large_circle.cut(Line2D::from_n_and_r0(
            vec2(F::one(), F::zero()),
            vec2(F::from(large_side_cut_distance as i128), F::zero()),
        ));

        arch.union(small_circle_l);
        arch.union(small_circle_r);
        arch.union(large_circle);

        arch.cut(Line2D::from_n_and_r0(
            vec2(F::zero(), -F::one()),
            vec2(F::zero(), F::zero()),
        ));

        arch
    }
}

impl FourCentered {
    /// TODO: actual h is lower than given h
    pub fn build<F>(&self, width: i128, height: i128) -> BspTree2D<F>
    where
        F: Field + Integer + From<i128>,
    {
        let d = (width - self.three_centered_width) / 2;

        let three_centered = ThreeCentered {
            r_small: self.r_small,
            arch_height: self.arch_height,
            segment_count_large: self.segment_count_large,
            segment_count_small: self.segment_count_small,
        };

        let mut left_arch = three_centered.build(self.three_centered_width, height);
        let mut right_arch = left_arch.clone();

        left_arch.translate([-d, 0]);
        right_arch.translate([d, 0]);

        left_arch.intersect(right_arch);

        left_arch
    }
}

impl RoundedCorners {
    pub fn build<F>(&self, width: i128, height: i128) -> BspTree2D<F>
    where
        F: Field + Integer + From<i128>,
    {
        let width_inner = width - self.radius * 2;

        let mut arch_left = round_arch(self.radius * 2, height, self.segment_count, R_BB);
        arch_left.translate([-width_inner / 2, 0]);

        let mut arch_right = arch_left.clone();
        arch_right.mirror_x();

        let mut base = square_arch(width_inner, height, R_BB);

        base.union(arch_left);
        base.union(arch_right);

        base
    }
}

/// i.e. house with angled roof
impl Triangular {
    pub fn build<F>(&self, width: i128, height: i128) -> BspTree2D<F>
    where
        F: Field + Integer + From<i128>,
    {
        let rx = F::from(width / 2);

        let points: Vec<_> = vec![
            vec2(rx.clone(), F::zero()),
            vec2(rx.clone(), F::from(height - self.arch_height)),
            vec2(F::zero(), F::from(height)),
            vec2(-rx.clone(), F::from(height - self.arch_height)),
            vec2(-rx, F::zero()),
        ];

        BspTree2D::from_verts(points.into_iter(), F::from(R_BB))
    }
}

// TODO: shouldered arch, trefoil arch, triangle, mansard roof-arches, multifoil arch, horseshoe arch, tudor arch: BUT: they contain concave parts; which might self-intersect during sweeping.
// TODO: min profile "inset" depth is min radius of profile., i.e. smallest radius in three centered arch; =>
