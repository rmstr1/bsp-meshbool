#[derive(Copy, Clone, Debug, Default, PartialEq)]
pub struct Point3 {
    pub x: i64,
    pub y: i64,
    pub z: i64,
}

impl Point3 {
    pub fn new(x: i64, y: i64, z: i64) -> Point3 {
        Point3 { x, y, z }
    }

    pub fn dot(self, other: Point3) -> i64 {
        self.x * other.x + self.y * other.y + self.z * other.z
    }

    pub fn cross(self, other: Point3) -> Point3 {
        Point3::new(
            self.y * other.z - self.z * other.y,
            self.z * other.x - self.x * other.z,
            self.x * other.y - self.y * other.x,
        )
    }

    /// calculates coplanarity of self with respect to the plane spanned by u, v, p:
    /// returns:
    /// 0 if self, u, v, p are coplanar;
    /// N > 0 if self is above the plane spanned by u, v, p, with up direction given by the right hand rule
    /// N < 0 if self is below the plane spanned by u, v, p, with up direction given by the right hand rule
    pub fn coplanarity(self, u: Point3, v: Point3, p: Point3) -> i64 {
        let a = u.x - self.x;
        let b = u.y - self.y;
        let c = u.z - self.z;

        let d = v.x - self.x;
        let e = v.y - self.y;
        let f = v.z - self.z;

        let g = p.x - self.x;
        let h = p.y - self.y;
        let i = p.z - self.z;

        // return the determinant
        // | a b c |
        // | d e f |
        // | g h i |

        (a * e * i) + (b * f * g) + (c * d * h) - (c * e * g) - (b * d * i) - (a * f * h)
    }
}
