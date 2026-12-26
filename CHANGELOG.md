## 0.2.1

- Licence: MIT, everywhere and only MIT.
- Visitor-facing README: install, latest release, version history.

# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [0.2.0]

### Fixed
- Thin triangles along the hull were missing, because the super-triangle was too near.
- A fixed tolerance in the circle test gave triangles that were not Delaunay, and failed at small scale or far from the origin.
- A NaN or infinite point destroyed the whole result.
- A new `QuadEdge` had its dual edges wrong, so `lnext` of a lone edge returned itself.
- `delete_edge` removed the neighbouring edge from the ring.
- `VoronoiEdge::site_left` could be on the right.
- `circumcircle` lost precision far from the origin and gave up on small triangles.
- `examples/basic.rs` did not compile.

### Changed
- Triangles from `triangulate` and flipped triangles are counter-clockwise.
- `in_circumcircle` is exact.
- New dependency: `robust`.

### Added
- `QuadEdgeSubdivision::oprev`.

## [0.1.0] - 2026-06-08

### Added
- Initial release
