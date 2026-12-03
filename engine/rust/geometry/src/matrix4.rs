//! 4x4 matrix type for 3D transformations
//!
//! Mirrors the C++ Transform3d / Eigen::Matrix4d types

use crate::point::Point3d;
use crate::vector3::Vector3;
use crate::constants::DEG_TO_RAD;

/// 4x4 column-major matrix
#[derive(Clone, Copy, Debug, Default)]
#[repr(C)]
pub struct Matrix4x4 {
    // Column-major storage (matches OpenGL/Eigen convention)
    pub m: [[f64; 4]; 4],
}

impl Matrix4x4 {
    pub fn identity() -> Self {
        Self {
            m: [
                [1.0, 0.0, 0.0, 0.0],
                [0.0, 1.0, 0.0, 0.0],
                [0.0, 0.0, 1.0, 0.0],
                [0.0, 0.0, 0.0, 1.0],
            ],
        }
    }

    pub fn zero() -> Self {
        Self {
            m: [[0.0; 4]; 4],
        }
    }

    pub fn translation(x: f64, y: f64, z: f64) -> Self {
        let mut m = Self::identity();
        m.m[0][3] = x;
        m.m[1][3] = y;
        m.m[2][3] = z;
        m
    }

    pub fn translation_vec(v: &Vector3) -> Self {
        Self::translation(v.x, v.y, v.z)
    }

    pub fn rotation_x(angle_rad: f64) -> Self {
        let c = angle_rad.cos();
        let s = angle_rad.sin();
        let mut m = Self::identity();
        m.m[1][1] = c;
        m.m[1][2] = -s;
        m.m[2][1] = s;
        m.m[2][2] = c;
        m
    }

    pub fn rotation_y(angle_rad: f64) -> Self {
        let c = angle_rad.cos();
        let s = angle_rad.sin();
        let mut m = Self::identity();
        m.m[0][0] = c;
        m.m[0][2] = s;
        m.m[2][0] = -s;
        m.m[2][2] = c;
        m
    }

    pub fn rotation_z(angle_rad: f64) -> Self {
        let c = angle_rad.cos();
        let s = angle_rad.sin();
        let mut m = Self::identity();
        m.m[0][0] = c;
        m.m[0][1] = -s;
        m.m[1][0] = s;
        m.m[1][1] = c;
        m
    }

    pub fn rotation_degrees_z(angle_deg: f64) -> Self {
        Self::rotation_z(angle_deg * DEG_TO_RAD)
    }

    pub fn scale(sx: f64, sy: f64, sz: f64) -> Self {
        let mut m = Self::identity();
        m.m[0][0] = sx;
        m.m[1][1] = sy;
        m.m[2][2] = sz;
        m
    }

    pub fn scale_uniform(s: f64) -> Self {
        Self::scale(s, s, s)
    }

    pub fn multiply(&self, rhs: &Matrix4x4) -> Matrix4x4 {
        let mut result = Self::zero();
        for i in 0..4 {
            for j in 0..4 {
                result.m[i][j] = self.m[i][0] * rhs.m[0][j]
                    + self.m[i][1] * rhs.m[1][j]
                    + self.m[i][2] * rhs.m[2][j]
                    + self.m[i][3] * rhs.m[3][j];
            }
        }
        result
    }

    pub fn transform_point(&self, p: &Point3d) -> Point3d {
        Point3d::new(
            self.m[0][0] * p.x + self.m[0][1] * p.y + self.m[0][2] * p.z + self.m[0][3],
            self.m[1][0] * p.x + self.m[1][1] * p.y + self.m[1][2] * p.z + self.m[1][3],
            self.m[2][0] * p.x + self.m[2][1] * p.y + self.m[2][2] * p.z + self.m[2][3],
        )
    }

    pub fn transform_vector(&self, v: &Vector3) -> Vector3 {
        Vector3::new(
            self.m[0][0] * v.x + self.m[0][1] * v.y + self.m[0][2] * v.z,
            self.m[1][0] * v.x + self.m[1][1] * v.y + self.m[1][2] * v.z,
            self.m[2][0] * v.x + self.m[2][1] * v.y + self.m[2][2] * v.z,
        )
    }

    pub fn transpose(&self) -> Matrix4x4 {
        let mut result = Self::zero();
        for i in 0..4 {
            for j in 0..4 {
                result.m[i][j] = self.m[j][i];
            }
        }
        result
    }

    pub fn is_identity(&self) -> bool {
        let ident = Self::identity();
        for i in 0..4 {
            for j in 0..4 {
                if (self.m[i][j] - ident.m[i][j]).abs() > crate::constants::EPSILON {
                    return false;
                }
            }
        }
        true
    }
}

impl std::ops::Mul for Matrix4x4 {
    type Output = Matrix4x4;
    fn mul(self, rhs: Matrix4x4) -> Matrix4x4 {
        self.multiply(&rhs)
    }
}

impl std::ops::Mul<Point3d> for Matrix4x4 {
    type Output = Point3d;
    fn mul(self, p: Point3d) -> Point3d {
        self.transform_point(&p)
    }
}

impl std::ops::Mul<Vector3> for Matrix4x4 {
    type Output = Vector3;
    fn mul(self, v: Vector3) -> Vector3 {
        self.transform_vector(&v)
    }
}

/// Alias matching C++ Transform3d
pub type Transform3d = Matrix4x4;