pub fn add(a: [f64; 3], b: [f64; 3]) -> [f64; 3] { [a[0] + b[0], a[1] + b[1], a[2] + b[2]] }

pub fn sub(a: [f64; 3], b: [f64; 3]) -> [f64; 3] { [a[0] - b[0], a[1] - b[1], a[2] - b[2]] }

pub fn scale(v: [f64; 3], scalar: f64) -> [f64; 3] { [v[0] * scalar, v[1] * scalar, v[2] * scalar] }

pub use scale as mul;

pub fn dot(a: [f64; 3], b: [f64; 3]) -> f64 { a[2].mul_add(b[2], a[1].mul_add(b[1], a[0] * b[0])) }

pub fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[2].mul_add(-b[1], a[1] * b[2]),
        a[0].mul_add(-b[2], a[2] * b[0]),
        a[1].mul_add(-b[0], a[0] * b[1]),
    ]
}

pub use monstertruck_core::scalar::{
    canonical_direction, canonical_unit_direction, norm3 as norm, normalize3 as normalize,
};

/// Select the least-aligned coordinate axis, with stable X/Y/Z tie breaking.
/// The caller supplies its own minimum usable perpendicular length.
pub fn deterministic_perpendicular(normal: [f64; 3], min_norm: f64) -> Option<[f64; 3]> {
    let seed = if normal[0].abs() <= normal[1].abs() && normal[0].abs() <= normal[2].abs() {
        [1.0, 0.0, 0.0]
    } else if normal[1].abs() <= normal[2].abs() {
        [0.0, 1.0, 0.0]
    } else {
        [0.0, 0.0, 1.0]
    };
    normalize(cross(normal, seed), min_norm)
}

pub fn closest_point_on_unit_line_to_origin(origin: [f64; 3], direction: [f64; 3]) -> [f64; 3] {
    sub(origin, scale(direction, dot(origin, direction)))
}

pub fn point_to_unit_line_distance(point: [f64; 3], origin: [f64; 3], direction: [f64; 3]) -> f64 {
    norm(cross(sub(point, origin), direction))
}

pub fn distance(a: [f64; 3], b: [f64; 3]) -> f64 { norm(sub(a, b)) }

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn perpendicular_is_deterministic_and_respects_the_caller_threshold() {
        assert_eq!(
            deterministic_perpendicular([0.0, 0.0, 2.0], 0.0),
            Some([0.0, 1.0, 0.0])
        );
        assert_eq!(deterministic_perpendicular([0.0, 0.0, 2.0], 2.0), None);
        assert_eq!(deterministic_perpendicular([0.0; 3], 0.0), None);
        assert_eq!(deterministic_perpendicular([f64::NAN, 0.0, 1.0], 0.0), None);
    }

    #[test]
    fn normalization_keeps_tolerance_policy_explicit() {
        assert_eq!(normalize([3.0, 0.0, 4.0], 0.0), Some([0.6, 0.0, 0.8]));
        assert_eq!(normalize([1.0e-9, 0.0, 0.0], 1.0e-9), None);
        assert_eq!(normalize([0.0, 0.0, 0.0], 0.0), None);
        assert_eq!(normalize([f64::NAN, 0.0, 0.0], 0.0), None);
        assert_eq!(normalize([1.0, 0.0, 0.0], f64::NAN), None);
        assert!(norm([1.0e308, 1.0e308, 0.0]).is_finite());
        assert!(norm([1.0e-300, 0.0, 0.0]) > 0.0);
        assert_eq!(
            canonical_direction([1.0e-13, -1.0, -0.0]),
            [-1.0e-13, 1.0, 0.0]
        );
        assert_eq!(
            closest_point_on_unit_line_to_origin([4.0, 3.0, 0.0], [1.0, 0.0, 0.0]),
            [0.0, 3.0, 0.0]
        );
        assert_eq!(
            point_to_unit_line_distance([2.0, 3.0, 0.0], [0.0, 0.0, 0.0], [1.0, 0.0, 0.0]),
            3.0
        );
    }
}
