//! Point types for 2D and 3D geometry
//!
//! Mirrors the C++ Point/Point3 types from libslic3r/Point.hpp

use crate::vector3::Vector3;
use crate::constants::EPSILON;

/// 2D point in scaled integer coordinates (see geometry::constants::SCALING_FACTOR).
///
/// i32 at that factor spans about +/-2147 mm. The C++ engine's coord_t is i64, so this is
/// deliberately narrower: wide enough for any printer, not for arbitrary CAD geometry.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash)]
#[repr(C)]
pub struct Point2d {
    pub x: i32,
    pub y: i32,
}

impl Point2d {
    pub fn new(x: i32, y: i32) -> Self {
        Self { x, y }
    }

    pub fn zero() -> Self {
        Self { x: 0, y: 0 }
    }

    pub fn distance_to(&self, other: &Point2d) -> f64 {
        let dx = (self.x - other.x) as f64;
        let dy = (self.y - other.y) as f64;
        (dx * dx + dy * dy).sqrt()
    }

    pub fn distance_squared_to(&self, other: &Point2d) -> f64 {
        let dx = (self.x - other.x) as f64;
        let dy = (self.y - other.y) as f64;
        dx * dx + dy * dy
    }

    pub fn to_f64(&self) -> Point2f {
        Point2f::new(self.x as f64, self.y as f64)
    }

    pub fn from_f64(p: &Point2f) -> Self {
        Self::new(p.x.round() as i32, p.y.round() as i32)
    }
}

impl std::ops::Add for Point2d {
    type Output = Point2d;
    fn add(self, rhs: Point2d) -> Point2d {
        Point2d::new(self.x + rhs.x, self.y + rhs.y)
    }
}

impl std::ops::Sub for Point2d {
    type Output = Point2d;
    fn sub(self, rhs: Point2d) -> Point2d {
        Point2d::new(self.x - rhs.x, self.y - rhs.y)
    }
}

impl std::ops::Mul<i32> for Point2d {
    type Output = Point2d;
    fn mul(self, rhs: i32) -> Point2d {
        Point2d::new(self.x * rhs, self.y * rhs)
    }
}

impl std::ops::Div<i32> for Point2d {
    type Output = Point2d;
    fn div(self, rhs: i32) -> Point2d {
        Point2d::new(self.x / rhs, self.y / rhs)
    }
}

/// 2D point with f64 coordinates
#[derive(Clone, Copy, Debug, Default, PartialEq)]
#[repr(C)]
pub struct Point2f {
    pub x: f64,
    pub y: f64,
}

impl Point2f {
    pub fn new(x: f64, y: f64) -> Self {
        Self { x, y }
    }

    pub fn zero() -> Self {
        Self { x: 0.0, y: 0.0 }
    }

    pub fn distance_to(&self, other: &Point2f) -> f64 {
        let dx = self.x - other.x;
        let dy = self.y - other.y;
        (dx * dx + dy * dy).sqrt()
    }

    pub fn distance_squared_to(&self, other: &Point2f) -> f64 {
        let dx = self.x - other.x;
        let dy = self.y - other.y;
        dx * dx + dy * dy
    }

    pub fn to_i32(&self) -> Point2d {
        Point2d::new(self.x.round() as i32, self.y.round() as i32)
    }

    pub fn cast_i32(&self) -> Point2d {
        Point2d::new(self.x as i32, self.y as i32)
    }
}

impl std::ops::Add for Point2f {
    type Output = Point2f;
    fn add(self, rhs: Point2f) -> Point2f {
        Point2f::new(self.x + rhs.x, self.y + rhs.y)
    }
}

impl std::ops::Sub for Point2f {
    type Output = Point2f;
    fn sub(self, rhs: Point2f) -> Point2f {
        Point2f::new(self.x - rhs.x, self.y - rhs.y)
    }
}

impl std::ops::Mul<f64> for Point2f {
    type Output = Point2f;
    fn mul(self, rhs: f64) -> Point2f {
        Point2f::new(self.x * rhs, self.y * rhs)
    }
}

impl std::ops::Div<f64> for Point2f {
    type Output = Point2f;
    fn div(self, rhs: f64) -> Point2f {
        Point2f::new(self.x / rhs, self.y / rhs)
    }
}

/// 3D point with f64 coordinates (mirrors C++ Point3)
#[derive(Clone, Copy, Debug, Default, PartialEq)]
#[repr(C)]
pub struct Point3d {
    pub x: f64,
    pub y: f64,
    pub z: f64,
}

impl Point3d {
    pub fn new(x: f64, y: f64, z: f64) -> Self {
        Self { x, y, z }
    }

    pub fn zero() -> Self {
        Self { x: 0.0, y: 0.0, z: 0.0 }
    }

    pub fn distance_to(&self, other: &Point3d) -> f64 {
        let dx = self.x - other.x;
        let dy = self.y - other.y;
        let dz = self.z - other.z;
        (dx * dx + dy * dy + dz * dz).sqrt()
    }

    pub fn distance_squared_to(&self, other: &Point3d) -> f64 {
        let dx = self.x - other.x;
        let dy = self.y - other.y;
        let dz = self.z - other.z;
        dx * dx + dy * dy + dz * dz
    }

    pub fn to_2d(&self) -> Point2f {
        Point2f::new(self.x, self.y)
    }

    pub fn dot(&self, other: &Point3d) -> f64 {
        self.x * other.x + self.y * other.y + self.z * other.z
    }

    pub fn cross(&self, other: &Point3d) -> Point3d {
        Point3d::new(
            self.y * other.z - self.z * other.y,
            self.z * other.x - self.x * other.z,
            self.x * other.y - self.y * other.x,
        )
    }

    pub fn norm(&self) -> f64 {
        (self.x * self.x + self.y * self.y + self.z * self.z).sqrt()
    }

    pub fn norm_squared(&self) -> f64 {
        self.x * self.x + self.y * self.y + self.z * self.z
    }

    pub fn normalized(&self) -> Point3d {
        let len = self.norm();
        if len < EPSILON {
            Point3d::new(0.0, 0.0, 0.0)
        } else {
            Point3d::new(self.x / len, self.y / len, self.z / len)
        }
    }

    pub fn from_vec3(v: &Vector3) -> Self {
        Point3d::new(v.x, v.y, v.z)
    }
}

impl std::ops::Add for Point3d {
    type Output = Point3d;
    fn add(self, rhs: Point3d) -> Point3d {
        Point3d::new(self.x + rhs.x, self.y + rhs.y, self.z + rhs.z)
    }
}

impl std::ops::Sub for Point3d {
    type Output = Point3d;
    fn sub(self, rhs: Point3d) -> Point3d {
        Point3d::new(self.x - rhs.x, self.y - rhs.y, self.z - rhs.z)
    }
}

impl std::ops::Mul<f64> for Point3d {
    type Output = Point3d;
    fn mul(self, rhs: f64) -> Point3d {
        Point3d::new(self.x * rhs, self.y * rhs, self.z * rhs)
    }
}

impl std::ops::Div<f64> for Point3d {
    type Output = Point3d;
    fn div(self, rhs: f64) -> Point3d {
        Point3d::new(self.x / rhs, self.y / rhs, self.z / rhs)
    }
}

impl From<Vector3> for Point3d {
    fn from(v: Vector3) -> Self {
        Point3d::new(v.x, v.y, v.z)
    }
}

impl From<Point3d> for Vector3 {
    fn from(p: Point3d) -> Self {
        Vector3::new(p.x, p.y, p.z)
    }
}

/// Alias matching C++ Point3 usage
pub type Point3 = Point3d;

/// Alias matching C++ Point usage (2D integer)
pub type Point = Point2d;