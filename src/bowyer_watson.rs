//! Bowyer-Watson algorithm for Delaunay triangulation.
//!
//! Incrementally inserts points into a triangulation, maintaining the
//! Delaunay property by removing and re-triangulating affected triangles.
//!
//! Outside the hull there is no "super-triangle" with real coordinates. Each
//! hull edge has a ghost triangle whose third corner is at infinity.

use std::collections::HashSet;

use crate::predicates::{in_circle, orient};
use crate::triangle::{Point, Triangle};

/// The corner at infinity.
const GHOST: usize = usize::MAX;

/// Compute the Delaunay triangulation of a set of points using the Bowyer-Watson algorithm.
///
/// Returns counter-clockwise triangles as vertex index triples. They cover the
/// convex hull. Repeated points are used once, and points with a NaN or
/// infinite coordinate not at all. Fewer than three points, or points all on
/// one line, give no triangles.
pub fn triangulate(points: &[Point]) -> Vec<Triangle> {
    let finite: Vec<usize> = (0..points.len())
        .filter(|&i| points[i].x.is_finite() && points[i].y.is_finite())
        .collect();

    // Start from the first three points that are not on one line.
    let Some(&a) = finite.first() else {
        return Vec::new();
    };
    let Some(&b) = finite.iter().find(|&&i| points[i] != points[a]) else {
        return Vec::new();
    };
    let side = |i: usize| orient(&points[a], &points[b], &points[i]);
    let Some(&c) = finite.iter().find(|&&i| side(i) != 0.0) else {
        return Vec::new();
    };
    let (b, c) = if side(c) > 0.0 { (b, c) } else { (c, b) };

    let mut triangles = vec![[a, b, c], [b, a, GHOST], [c, b, GHOST], [a, c, GHOST]];

    for &i in &finite {
        let p = &points[i];
        let (bad, kept): (Vec<_>, Vec<_>) = triangles
            .into_iter()
            .partition(|t| is_broken_by(points, t, p));
        triangles = kept;

        // The boundary of the hole: edges whose other side is not also bad.
        let edges: Vec<(usize, usize)> = bad
            .iter()
            .flat_map(|t| [(t[0], t[1]), (t[1], t[2]), (t[2], t[0])])
            .collect();
        let inside: HashSet<(usize, usize)> = edges.iter().copied().collect();
        for (u, v) in edges {
            if inside.contains(&(v, u)) {
                continue;
            }
            // Keep the ghost corner last.
            triangles.push(if u == GHOST {
                [v, i, GHOST]
            } else if v == GHOST {
                [i, u, GHOST]
            } else {
                [u, v, i]
            });
        }
    }

    triangles
        .into_iter()
        .filter(|t| t[2] != GHOST)
        .map(|[a, b, c]| Triangle::new(a, b, c))
        .collect()
}

/// Whether inserting `p` removes this triangle. A repeated point removes none.
fn is_broken_by(points: &[Point], &[a, b, c]: &[usize; 3], p: &Point) -> bool {
    let (pa, pb) = (&points[a], &points[b]);
    if c != GHOST {
        return in_circle(pa, pb, &points[c], p) > 0.0;
    }
    // The "circle" of a ghost is the half plane beyond its hull edge, plus the
    // inside of the edge itself.
    let side = orient(pa, pb, p);
    side > 0.0
        || (side == 0.0
            && *p != *pa
            && *p != *pb
            && p.x >= pa.x.min(pb.x)
            && p.x <= pa.x.max(pb.x)
            && p.y >= pa.y.min(pb.y)
            && p.y <= pa.y.max(pb.y))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_basic_triangulation() {
        let pts = vec![
            Point::new(0.0, 0.0),
            Point::new(1.0, 0.0),
            Point::new(0.5, 1.0),
            Point::new(1.5, 1.0),
        ];
        let tris = triangulate(&pts);
        assert!(tris.len() >= 2);
        // Euler's formula: T = 2n - 2 - h for n points with h on convex hull
        // For 4 points with convex hull of 4: T = 2
        assert_eq!(tris.len(), 2);
    }

    #[test]
    fn test_three_points() {
        let pts = vec![
            Point::new(0.0, 0.0),
            Point::new(1.0, 0.0),
            Point::new(0.0, 1.0),
        ];
        let tris = triangulate(&pts);
        assert_eq!(tris.len(), 1);
    }

    #[test]
    fn test_two_points() {
        let pts = vec![Point::new(0.0, 0.0), Point::new(1.0, 1.0)];
        let tris = triangulate(&pts);
        assert!(tris.is_empty());
    }

    #[test]
    fn test_collinear_points() {
        let pts = vec![
            Point::new(0.0, 0.0),
            Point::new(1.0, 0.0),
            Point::new(2.0, 0.0),
            Point::new(3.0, 0.0),
        ];
        let tris = triangulate(&pts);
        // Collinear points may produce degenerate triangles or none
        for t in &tris {
            assert!(t.area(&pts) >= -1e-6);
        }
    }

    #[test]
    fn test_square_points() {
        let pts = vec![
            Point::new(0.0, 0.0),
            Point::new(1.0, 0.0),
            Point::new(1.0, 1.0),
            Point::new(0.0, 1.0),
        ];
        let tris = triangulate(&pts);
        assert_eq!(tris.len(), 2);
        // Total area should be ~1.0
        let total_area: f64 = tris.iter().map(|t| t.area(&pts)).sum();
        assert!((total_area - 1.0).abs() < 1e-6);
    }

    #[test]
    fn test_delaunay_property() {
        // Verify no point is inside any circumcircle
        let pts = vec![
            Point::new(0.0, 0.0),
            Point::new(2.0, 0.0),
            Point::new(1.0, 2.0),
            Point::new(0.5, 0.5),
            Point::new(1.5, 0.5),
        ];
        let tris = triangulate(&pts);
        for t in &tris {
            let (center, r_sq) = t.circumcircle(&pts);
            for (i, p) in pts.iter().enumerate() {
                if t.contains_vertex(i) {
                    continue;
                }
                let d = center.dist_sq(p);
                assert!(
                    d >= r_sq - 1e-6,
                    "Point {} inside circumcircle of triangle {:?}",
                    i,
                    t
                );
            }
        }
    }

    #[test]
    fn test_all_vertices_valid() {
        let pts = vec![
            Point::new(0.0, 0.0),
            Point::new(1.0, 0.0),
            Point::new(0.5, 1.0),
            Point::new(-0.5, 0.5),
            Point::new(1.5, 0.5),
        ];
        let tris = triangulate(&pts);
        let n = pts.len();
        for t in &tris {
            assert!(t.a < n);
            assert!(t.b < n);
            assert!(t.c < n);
        }
    }

    #[test]
    fn test_grid_triangulation() {
        let mut pts = Vec::new();
        for i in 0..4 {
            for j in 0..4 {
                pts.push(Point::new(i as f64, j as f64));
            }
        }
        let tris = triangulate(&pts);
        // 4x4 grid = 16 points, expected ~18 triangles
        assert!(tris.len() >= 10);
    }
}
