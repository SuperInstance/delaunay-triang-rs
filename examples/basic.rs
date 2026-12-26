//! Basic usage example for delaunay-triang-rs
//!
//! Run with: cargo run --example basic

use delaunay_triang_rs::bowyer_watson::triangulate;
use delaunay_triang_rs::Point;

fn main() {
    let points = [
        Point::new(0.0, 0.0),
        Point::new(2.0, 0.0),
        Point::new(1.0, 2.0),
        Point::new(1.0, 0.5),
    ];
    for t in triangulate(&points) {
        println!("triangle {:?}", t.vertices());
    }
}
