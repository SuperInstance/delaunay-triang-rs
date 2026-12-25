//! Exact orientation and in-circle tests (Shewchuk's, from the `robust` crate).

use crate::triangle::Point;

fn coord(p: &Point) -> robust::Coord<f64> {
    robust::Coord { x: p.x, y: p.y }
}

/// Positive when a, b, c turn counter-clockwise, zero when on one line.
pub(crate) fn orient(a: &Point, b: &Point, c: &Point) -> f64 {
    robust::orient2d(coord(a), coord(b), coord(c))
}

/// Positive when `d` is strictly inside the circle of the counter-clockwise
/// triangle abc.
pub(crate) fn in_circle(a: &Point, b: &Point, c: &Point, d: &Point) -> f64 {
    robust::incircle(coord(a), coord(b), coord(c), coord(d))
}
