//! The empty-circle property and hull coverage, checked with integer arithmetic.

use delaunay_triang_rs::bowyer_watson::triangulate;
use delaunay_triang_rs::edge_flip::edge_flip_delaunay;
use delaunay_triang_rs::quad_edge::{EdgeRef, QuadEdgeSubdivision};
use delaunay_triang_rs::voronoi::VoronoiDiagram;
use delaunay_triang_rs::{Point, Triangle};
use std::collections::{BTreeSet, HashSet};

type P = (i64, i64);

struct Rng(u64);
impl Rng {
    fn below(&mut self, n: u64) -> u64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        self.0 % n
    }
}

fn cross(o: P, a: P, b: P) -> i128 {
    (a.0 - o.0) as i128 * (b.1 - o.1) as i128 - (a.1 - o.1) as i128 * (b.0 - o.0) as i128
}

/// Positive when `d` is strictly inside the circle of the CCW triangle abc.
fn in_circle(a: P, b: P, c: P, d: P) -> i128 {
    let row = |p: P| {
        let x = (p.0 - d.0) as i128;
        let y = (p.1 - d.1) as i128;
        (x, y, x * x + y * y)
    };
    let (a, b, c) = (row(a), row(b), row(c));
    a.0 * (b.1 * c.2 - b.2 * c.1) - a.1 * (b.0 * c.2 - b.2 * c.0) + a.2 * (b.0 * c.1 - b.1 * c.0)
}

/// Twice the area of the convex hull.
fn hull_area(points: &BTreeSet<P>) -> i128 {
    let sorted: Vec<P> = points.iter().copied().collect();
    let mut hull: Vec<P> = Vec::new();
    for pass in [sorted.clone(), sorted.iter().rev().copied().collect()] {
        let start = hull.len();
        for p in pass {
            while hull.len() >= start + 2
                && cross(hull[hull.len() - 2], hull[hull.len() - 1], p) <= 0
            {
                hull.pop();
            }
            hull.push(p);
        }
        hull.pop();
    }
    (1..hull.len().saturating_sub(1))
        .map(|i| cross(hull[0], hull[i], hull[i + 1]))
        .sum()
}

fn to_f64(points: &[P]) -> Vec<Point> {
    points
        .iter()
        .map(|p| Point::new(p.0 as f64, p.1 as f64))
        .collect()
}

fn check(points: &[P], triangles: &[Triangle]) {
    let distinct: BTreeSet<P> = points.iter().copied().collect();
    let mut used = BTreeSet::new();
    let mut edges = HashSet::new();
    let mut area = 0;
    for t in triangles {
        let [a, b, c] = t.vertices().map(|i| points[i]);
        let twice = cross(a, b, c);
        assert!(twice > 0, "not counter-clockwise: {points:?} {t:?}");
        area += twice;
        for &p in &distinct {
            assert!(in_circle(a, b, c, p) <= 0, "{p:?} inside {t:?}: {points:?}");
        }
        for e in [(a, b), (b, c), (c, a)] {
            assert!(edges.insert(e), "overlap: {points:?}");
        }
        used.extend([a, b, c]);
    }
    assert_eq!(area, hull_area(&distinct), "hull not covered: {points:?}");
    if area > 0 {
        assert_eq!(used, distinct, "point left out: {points:?}");
    } else {
        assert!(triangles.is_empty(), "{points:?}");
    }
}

/// Small grids give many collinear, cocircular and repeated points.
fn point_sets() -> Vec<Vec<P>> {
    let mut r = Rng(7);
    let mut sets = vec![vec![], vec![(0, 0)], vec![(1, 1); 5]];
    for _ in 0..3000 {
        let size = 2 + r.below(9);
        let n = 3 + r.below(20);
        sets.push(
            (0..n)
                .map(|_| (r.below(size) as i64, r.below(size) as i64))
                .collect(),
        );
    }
    for _ in 0..300 {
        sets.push(
            (0..3 + r.below(40))
                .map(|_| (r.below(100_000) as i64, r.below(100_000) as i64))
                .collect(),
        );
    }
    // A full grid, and points on one circle.
    sets.push((0..8).flat_map(|x| (0..8).map(move |y| (x, y))).collect());
    sets.push(vec![
        (5, 0),
        (4, 3),
        (3, 4),
        (0, 5),
        (-3, 4),
        (-4, 3),
        (-5, 0),
        (-4, -3),
        (-3, -4),
        (0, -5),
        (3, -4),
        (4, -3),
    ]);
    // Collinear, then one point off the line.
    let mut line: Vec<P> = (0..10).map(|i| (i, 2 * i)).collect();
    sets.push(line.clone());
    line.push((3, 0));
    sets.push(line);
    sets
}

#[test]
fn bowyer_watson_is_delaunay_and_covers_the_hull() {
    for points in point_sets() {
        check(&points, &triangulate(&to_f64(&points)));
    }
}

#[test]
fn thin_hull_edges_are_kept() {
    let points = [(0, 0), (2000, 0), (1000, 1), (1000, 1000)];
    check(&points, &triangulate(&to_f64(&points)));
}

#[test]
fn works_far_from_the_origin_and_at_small_scale() {
    let base = [(0, 0), (7, 1), (3, 5), (9, 9), (4, 2), (1, 8)];
    for (shift, scale) in [(1e9, 1.0), (0.0, 1e-9), (-3e12, 16.0)] {
        let moved: Vec<Point> = base
            .iter()
            .map(|p| Point::new(shift + p.0 as f64 * scale, shift + p.1 as f64 * scale))
            .collect();
        let triangles = triangulate(&moved);
        check(&base, &triangles);
        for t in &triangles {
            let (center, r_sq) = t.circumcircle(&moved);
            for v in t.vertices() {
                let d = center.dist_sq(&moved[v]);
                assert!((d - r_sq).abs() <= 1e-3 * r_sq, "{shift} {scale}");
            }
        }
    }
}

#[test]
fn non_finite_points_are_left_out() {
    let mut points = to_f64(&[(0, 0), (4, 0), (0, 4)]);
    points.push(Point::new(f64::NAN, 0.0));
    points.push(Point::new(f64::INFINITY, 1.0));
    let triangles = triangulate(&points);
    assert_eq!(triangles.len(), 1);
    assert!(triangles[0].vertices().iter().all(|&v| v < 3));
}

#[test]
fn edge_flip_reaches_delaunay_from_a_bad_start() {
    let mut r = Rng(9);
    for _ in 0..1000 {
        let points: Vec<P> = (0..3 + r.below(12))
            .map(|_| (r.below(30) as i64, r.below(30) as i64))
            .collect();
        // Start from a triangulation of the same hull that is usually not
        // Delaunay: that of the points sheared sideways.
        let sheared: Vec<P> = points.iter().map(|p| (p.0 + 7 * p.1, p.1)).collect();
        let mut triangles = triangulate(&to_f64(&sheared));
        edge_flip_delaunay(&to_f64(&points), &mut triangles);
        check(&points, &triangles);
    }
}

#[test]
fn voronoi_edges_separate_the_sites_they_name() {
    let mut r = Rng(11);
    for _ in 0..300 {
        let points: Vec<P> = (0..3 + r.below(15))
            .map(|_| (r.below(40) as i64, r.below(40) as i64))
            .collect();
        let sites = to_f64(&points);
        let diagram = VoronoiDiagram::from_delaunay(&sites, &triangulate(&sites));
        for e in &diagram.edges {
            let mid = Point::new((e.from.x + e.to.x) / 2.0, (e.from.y + e.to.y) / 2.0);
            let left = mid.distance(&sites[e.site_left]);
            assert!((left - mid.distance(&sites[e.site_right])).abs() < 1e-6 * (1.0 + left));
            assert!(sites
                .iter()
                .all(|s| mid.distance(s) > left - 1e-6 * (1.0 + left)));
            let (dx, dy) = (e.to.x - e.from.x, e.to.y - e.from.y);
            if dx.hypot(dy) > 1e-6 {
                let l = sites[e.site_left];
                assert!(dx * (l.y - mid.y) - dy * (l.x - mid.x) > 0.0, "{points:?}");
            }
        }
    }
}

#[test]
fn a_lone_quad_edge_has_one_face() {
    let mut q = QuadEdgeSubdivision::new();
    let e = q.make_edge(0, 1);
    assert_eq!(q.onext(e), e);
    assert_eq!(q.lnext(e), e.sym());
    assert_eq!(q.onext(e.rot()), e.rot_inv());
}

/// The edges around the origin of `e`.
fn ring(q: &QuadEdgeSubdivision, e: EdgeRef) -> Vec<EdgeRef> {
    let mut out = vec![e];
    let mut next = q.onext(e);
    while next != e {
        out.push(next);
        next = q.onext(next);
    }
    out
}

#[test]
fn delete_edge_removes_that_edge_from_its_ring() {
    let mut q = QuadEdgeSubdivision::new();
    let edges: Vec<EdgeRef> = (1..=4).map(|i| q.make_edge(0, i)).collect();
    for w in edges.windows(2) {
        q.splice(w[0], w[1]);
    }
    let before = ring(&q, edges[0]);
    assert_eq!(before.len(), 4);
    q.delete_edge(edges[2]);
    let want: Vec<EdgeRef> = before.into_iter().filter(|&e| e != edges[2]).collect();
    assert_eq!(ring(&q, edges[0]), want);
    assert_eq!(ring(&q, edges[2]), vec![edges[2]]);
}
